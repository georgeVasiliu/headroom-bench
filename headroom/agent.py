"""The solver loop. One model, three tools, two budgets.

The model's context is exactly: one fixed system line, the task prompt, and
what its own tool calls returned. Nothing else enters it.

Budgets: CPU seconds (RunEnv) and tokens. The token budget counts each token
once: everything the model writes, reasoning included, and everything it
reads for the first time (the prompt, then each tool result). Re-reading the
conversation on later calls is not charged to the budget, so the budget does
not depend on how many calls the work is split into. What the provider
bills in total is recorded, and capped separately as a cost backstop.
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
        "description": "Write text to a file under /work. Free of CPU charge; works after the CPU budget is spent.",
        "parameters": {"type": "object", "properties": {
            "path": {"type": "string"}, "content": {"type": "string"}},
            "required": ["path", "content"]}}},
    {"type": "function", "function": {
        "name": "score",
        "description": "Score a file under /work (default solution.txt) with the official verifier. Free of CPU charge.",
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
    def __init__(self, env, model, token_budget, max_turns=80, per_call_max_tokens=32000,
                 billed_cap=None, clock=time.time):
        self.env, self.model = env, model
        self.token_budget, self.max_turns = int(token_budget), int(max_turns)
        self.per_call_max_tokens = int(per_call_max_tokens)
        # Cost backstop: total tokens billed, re-reads included. Off unless set;
        # the turn limit already bounds it at about max_turns x token_budget / 2.
        self.billed_cap = int(billed_cap) if billed_cap is not None else None
        self.prompt_tokens = self.completion_tokens = 0   # as billed, summed over calls
        self.fresh_prompt_tokens = 0                      # prompt tokens seen for the first time
        self.turns = 0
        self._clock = clock
        self._log_path = os.path.join(env.run_dir, "transcript.jsonl")

    @property
    def tokens_used(self):
        """What the token budget counts: each token once."""
        return self.fresh_prompt_tokens + self.completion_tokens

    @property
    def billed_tokens(self):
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
                  per_call_max_tokens=self.per_call_max_tokens, billed_cap=self.billed_cap,
                  cpu_budget_s=self.env.ledger.budget_s)
        # Estimated size of what the next call adds to the context, and of the whole next prompt.
        fresh_est = sum(_est_tokens(m["content"]) for m in messages) + _est_tokens(json.dumps(TOOLS))
        prompt_est = fresh_est
        last_prompt = last_completion = 0
        served, providers = set(), set()
        status = None
        self.env.checkpoint()
        while status is None:
            allowance = self.token_budget - self.tokens_used - fresh_est
            if allowance < MIN_COMPLETION:
                status = "tokens"
                break
            if self.turns >= self.max_turns:
                status = "turns"
                break
            if self.billed_cap is not None and self.billed_tokens + prompt_est > self.billed_cap:
                status = "billed"
                break
            c = self.model.complete(messages, TOOLS, max_tokens=min(self.per_call_max_tokens, allowance))
            # First-time prompt tokens: what this prompt holds beyond the previous
            # prompt and the previous reply. Never negative, and the first call
            # is fresh in full.
            fresh = c.prompt_tokens if self.turns == 0 else max(0, c.prompt_tokens - last_prompt - last_completion)
            self.turns += 1
            self.prompt_tokens += c.prompt_tokens
            self.completion_tokens += c.completion_tokens
            self.fresh_prompt_tokens += fresh
            last_prompt, last_completion = c.prompt_tokens, c.completion_tokens
            if c.model:
                served.add(c.model)
            if getattr(c, "provider", None):
                providers.add(c.provider)
            self._log("usage", prompt_tokens=c.prompt_tokens, completion_tokens=c.completion_tokens,
                      fresh_prompt_tokens=fresh, model=c.model, provider=getattr(c, "provider", None),
                      finish_reason=c.finish_reason,
                      estimated_fresh=fresh_est, provider_usage=getattr(c, "usage_raw", None))
            added = 0
            try:
                msg = _clean_assistant(c.message)
            except ValueError as e:
                msg = {"role": "assistant", "content": c.message.get("content") if isinstance(c.message.get("content"), str) else None}
                note = {"role": "user", "content": "Your last tool call was malformed (%s). Send it again." % e}
                messages += [msg, note]
                self._log("message", message=msg); self._log("message", message=note)
                fresh_est = _est_tokens(note["content"])
                prompt_est = c.prompt_tokens + c.completion_tokens + fresh_est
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
            self.env.checkpoint()
            fresh_est = added
            prompt_est = c.prompt_tokens + c.completion_tokens + added
        final = self.env.score("solution.txt")
        best = self.env.checkpoint()
        result = {
            "status": status, "valid": final["valid"], "score": final["score"], "verifier": final["raw"][:200],
            "best_score": best["score"] if best else None,
            "turns": self.turns, "tokens_used": self.tokens_used, "token_budget": self.token_budget,
            "completion_tokens": self.completion_tokens, "fresh_prompt_tokens": self.fresh_prompt_tokens,
            "billed_prompt_tokens": self.prompt_tokens, "billed_tokens": self.billed_tokens, "billed_cap": self.billed_cap,
            "cpu_used_s": self.env.ledger.used_s, "cpu_budget_s": self.env.ledger.budget_s,
            "served_models": sorted(served), "served_providers": sorted(providers),
        }
        self._log("result", **result)
        return result
