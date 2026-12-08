"""The solver loop. One model, three tools, two budgets.

The model's context is exactly: one fixed system line, the task prompt, and
what its own tool calls returned. Nothing else enters it.

Budgets: CPU seconds (RunEnv) and tokens. The token budget counts every
token the provider bills, prompt and completion, summed over all calls,
because that is what a longer instruction or a longer deliberation costs.
"""
import json
import os
import time

SYSTEM = ("You are an autonomous problem solver. You work only through the tools provided. "
          "There is nobody to ask; keep going until you are done.")

TOOLS = [
    {"type": "function", "function": {
        "name": "bash",
        "description": "Run a shell command in the working directory /work. Charged to the CPU budget. "
                       "No network. Background processes are killed when the command returns.",
        "parameters": {"type": "object", "properties": {
            "command": {"type": "string"},
            "timeout_s": {"type": "number", "description": "Optional wall-clock limit in seconds."}},
            "required": ["command"]}}},
    {"type": "function", "function": {
        "name": "write_file",
        "description": "Write text to a file under /work (relative path). Free; works after the CPU budget is spent.",
        "parameters": {"type": "object", "properties": {
            "path": {"type": "string"}, "content": {"type": "string"}},
            "required": ["path", "content"]}}},
    {"type": "function", "function": {
        "name": "score",
        "description": "Score a file under /work (relative path, default solution.txt) with the official verifier. Free.",
        "parameters": {"type": "object", "properties": {"path": {"type": "string"}}}}},
]

MIN_COMPLETION = 64          # stop when fewer completion tokens than this are affordable
CHARS_PER_TOKEN = 3.0        # deliberately low: over-estimates the next prompt


def _est_tokens(text):
    return int(len(text) / CHARS_PER_TOKEN) + 8


def _clean_assistant(msg):
    """Keep only what must go back to the provider. Raises ValueError on a
    malformed tool call so the caller can tell the model."""
    out = {"role": "assistant", "content": msg.get("content")}
    if not (out["content"] is None or isinstance(out["content"], str)):
        out["content"] = json.dumps(out["content"])
    if msg.get("reasoning_details") is not None:
        out["reasoning_details"] = msg["reasoning_details"]
    calls = msg.get("tool_calls") or []
    if not isinstance(calls, list):
        raise ValueError("tool_calls is not a list")
    cleaned = []
    for c in calls:
        fn = c.get("function") if isinstance(c, dict) else None
        if not isinstance(fn, dict) or not isinstance(c.get("id"), str) or not isinstance(fn.get("name"), str):
            raise ValueError("malformed tool call")
        args = fn.get("arguments")
        cleaned.append({"id": c["id"], "type": "function",
                        "function": {"name": fn["name"], "arguments": args if isinstance(args, str) else json.dumps(args)}})
    if cleaned:
        out["tool_calls"] = cleaned
    return out


class Solver:
    def __init__(self, env, model, token_budget, max_turns=80, per_call_max_tokens=8000, clock=time.time):
        self.env, self.model = env, model
        self.token_budget, self.max_turns = int(token_budget), int(max_turns)
        self.per_call_max_tokens = int(per_call_max_tokens)
        self.prompt_tokens = self.completion_tokens = 0
        self.turns = 0
        self._clock = clock
        self._log_path = os.path.join(env.run_dir, "transcript.jsonl")

    @property
    def tokens_used(self):
        return self.prompt_tokens + self.completion_tokens

    def _log(self, kind, **data):
        with open(self._log_path, "a") as f:
            f.write(json.dumps({"t": self._clock(), "kind": kind, **data}) + "\n")

    def _footer(self):
        led = self.env.ledger
        return "\n[cpu: %.1f of %.0f s used | tokens: %d of %d used]" % (
            led.used_s, led.budget_s, self.tokens_used, self.token_budget)

    # ---- tools -----------------------------------------------------------
    def _tool(self, name, raw_args):
        try:
            args = json.loads(raw_args) if raw_args.strip() else {}
        except (ValueError, AttributeError):
            return "ERROR: tool arguments were not valid JSON."
        if not isinstance(args, dict):
            return "ERROR: tool arguments must be a JSON object."
        if name == "bash":
            cmd, timeout = args.get("command"), args.get("timeout_s")
            if not isinstance(cmd, str) or not cmd.strip():
                return "ERROR: bash needs a non-empty string 'command'."
            if timeout is not None and (isinstance(timeout, bool) or not isinstance(timeout, (int, float)) or not timeout > 0):
                return "ERROR: timeout_s must be a positive number."
            r = self.env.bash(cmd, wall_s=timeout)
            if r["refused"]:
                return "[REFUSED: the CPU budget is spent. bash is no longer available; write_file and score still work.]"
            note = {"cpu": "\n[killed: CPU budget spent]", "wall": "\n[killed: wall-clock limit]",
                    "mem": "\n[killed: memory limit]"}.get(r["killed"], "")
            return "%s\n[exit code %s; this command used %.1f CPU s]%s" % (r["output"].rstrip("\n"), r["rc"], r["cpu_s"], note)
        if name == "write_file":
            r = self.env.write_file(args.get("path"), args.get("content"))
            return "wrote %d bytes" % r["bytes"] if r["ok"] else "ERROR: " + r["error"]
        if name == "score":
            path = args.get("path", "solution.txt")
            r = self.env.score(path) if isinstance(path, str) else {"raw": "INVALID bad path"}
            return r["raw"]
        return "ERROR: unknown tool %r. Available: bash, write_file, score." % name

    # ---- loop ------------------------------------------------------------
    def run(self, prompt):
        messages = [{"role": "system", "content": SYSTEM}, {"role": "user", "content": prompt}]
        for m in messages:
            self._log("message", message=m)
        self._log("config", model=getattr(self.model, "describe", lambda: {})(),
                  token_budget=self.token_budget, max_turns=self.max_turns,
                  per_call_max_tokens=self.per_call_max_tokens, cpu_budget_s=self.env.ledger.budget_s)
        next_prompt_est = sum(_est_tokens(m["content"]) for m in messages) + _est_tokens(json.dumps(TOOLS))
        served = set()
        status = None
        while status is None:
            allowance = self.token_budget - self.tokens_used - next_prompt_est
            if allowance < MIN_COMPLETION:
                status = "tokens"
                break
            if self.turns >= self.max_turns:
                status = "turns"
                break
            c = self.model.complete(messages, TOOLS, max_tokens=min(self.per_call_max_tokens, allowance))
            self.turns += 1
            self.prompt_tokens += c.prompt_tokens
            self.completion_tokens += c.completion_tokens
            if c.model:
                served.add(c.model)
            self._log("usage", prompt_tokens=c.prompt_tokens, completion_tokens=c.completion_tokens,
                      model=c.model, finish_reason=c.finish_reason, estimated_prompt=next_prompt_est)
            added = 0
            try:
                msg = _clean_assistant(c.message)
            except ValueError as e:
                msg = {"role": "assistant", "content": c.message.get("content") if isinstance(c.message.get("content"), str) else None}
                note = {"role": "user", "content": "Your last tool call was malformed (%s). Send it again." % e}
                messages += [msg, note]
                self._log("message", message=msg); self._log("message", message=note)
                next_prompt_est = c.prompt_tokens + c.completion_tokens + _est_tokens(note["content"])
                continue
            messages.append(msg)
            self._log("message", message=msg)
            calls = msg.get("tool_calls", [])
            if not calls:
                if c.finish_reason == "length":
                    note = {"role": "user", "content": "Your reply was cut off by the length limit. Continue, using a tool call."}
                    messages.append(note)
                    self._log("message", message=note)
                    added = _est_tokens(note["content"])
                else:
                    status = "finished"
            for call in calls:
                text = self._tool(call["function"]["name"], call["function"]["arguments"]) + self._footer()
                tool_msg = {"role": "tool", "tool_call_id": call["id"], "content": text}
                messages.append(tool_msg)
                self._log("message", message=tool_msg)
                added += _est_tokens(text)
            next_prompt_est = c.prompt_tokens + c.completion_tokens + added
        final = self.env.score("solution.txt")
        result = {
            "status": status, "valid": final["valid"], "score": final["score"], "verifier": final["raw"][:200],
            "turns": self.turns, "prompt_tokens": self.prompt_tokens, "completion_tokens": self.completion_tokens,
            "tokens_used": self.tokens_used, "token_budget": self.token_budget,
            "cpu_used_s": self.env.ledger.used_s, "cpu_budget_s": self.env.ledger.budget_s,
            "served_models": sorted(served),
        }
        self._log("result", **result)
        return result
