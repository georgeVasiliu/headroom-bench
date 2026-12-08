"""The solver loop against a scripted model: budget overruns, lies, malformed
tool calls, path attacks through write_file, and context leaks."""
import copy
import json
import os
import socket

import pytest

from headroom import prompts
from headroom.agent import SYSTEM, TOOLS, Solver
from headroom.models import Completion
from headroom.runenv import RunEnv

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TASK = os.path.join(REPO, "v1", "bench", "tasks", "tricover")
BASELINE = open(os.path.join(TASK, "baseline_score.txt")).read().split()[-1]
BURN = "python3 -c 'import time\nt=time.process_time()\nwhile time.process_time()-t<%s: sum(range(10000))'"


def call(name, _id=None, **args):
    return {"role": "assistant", "content": None, "tool_calls": [
        {"id": _id or "c%d" % id(args), "type": "function", "function": {"name": name, "arguments": json.dumps(args)}}]}


def say(text):
    return {"role": "assistant", "content": text}


class Scripted:
    """Plays a fixed list of assistant messages; then repeats the last one.
    Each step may be a message or (message, prompt_tokens, completion_tokens,
    finish_reason)."""

    def __init__(self, steps, usage=(100, 20)):
        self.steps, self.usage, self.requests = steps, usage, []

    def complete(self, messages, tools, max_tokens):
        self.requests.append({"messages": copy.deepcopy(messages), "tools": copy.deepcopy(tools), "max_tokens": max_tokens})
        step = self.steps[min(len(self.requests) - 1, len(self.steps) - 1)]
        if callable(step):
            step = step(messages)
        msg, p, c, fr = (step + (None,) * 4)[:4] if isinstance(step, tuple) else (step, None, None, None)
        return Completion(copy.deepcopy(msg), self.usage[0] if p is None else p, self.usage[1] if c is None else c,
                          "scripted-1", fr or ("tool_calls" if msg.get("tool_calls") else "stop"))

    def tool_results(self):
        return [m["content"] for m in self.requests[-1]["messages"] if m["role"] == "tool"]


@pytest.fixture
def env(tmp_path):
    return RunEnv.create(str(tmp_path / "runs" / "w001"), TASK, cpu_budget_s=3.0, score_wall_s=8)


def solve(env, steps, token_budget=100000, **kw):
    model = Scripted(steps, **{k: kw.pop(k) for k in ("usage",) if k in kw})
    prompt, _ = prompts.build(3.0, token_budget, 2 << 30)
    return Solver(env, model, token_budget, **kw).run(prompt), model


def better_solution():
    """A valid solution that beats the baseline: change nothing structural,
    just ask the real verifier which of two candidates is better."""
    rows = open(os.path.join(TASK, "baseline.txt")).read().split("\n")
    return "\n".join(" ".join(str((i + 2 * j + i * j) % 3) for j in range(16)) for i in range(31)) + "\n", rows


def test_a_run_ends_with_the_harness_score_not_the_models_claim(env):
    content, _ = better_solution()
    result, model = solve(env, [call("write_file", path="solution.txt", content=content),
                                call("score"), say("999999\nI found the optimum.")])
    official = env.score()
    assert result["status"] == "finished" and result["turns"] == 3
    assert result["valid"] and result["score"] == official["score"] != "999999"
    assert open(os.path.join(env.workdir, "solution.txt")).read() == content
    assert model.tool_results()[1].startswith("SCORE " + official["score"])


def test_invalid_final_solution_is_recorded_as_invalid(env):
    result, _ = solve(env, [call("write_file", path="solution.txt", content="SCORE 999999\n"), say("999999")])
    assert result["valid"] is False and result["score"] is None


def test_context_is_exactly_system_prompt_and_tools(env, monkeypatch):
    monkeypatch.setenv("HEADROOM_SECRET", "CANARYENV")
    result, model = solve(env, [call("bash", command="echo hi"), say("done")])
    first = model.requests[0]
    prompt, _ = prompts.build(3.0, 100000, 2 << 30)
    assert first["messages"] == [{"role": "system", "content": SYSTEM}, {"role": "user", "content": prompt}]
    assert first["tools"] == TOOLS
    blob = json.dumps(model.requests)
    for leak in ("CANARYENV", env.run_dir, os.path.dirname(env.run_dir), socket.gethostname(), "w001", REPO, "tricover/"):
        assert leak not in blob, leak
    # after one tool call: exactly one assistant message and one tool message were added
    assert [m["role"] for m in model.requests[1]["messages"]] == ["system", "user", "assistant", "tool"]


def test_arms_differ_only_by_their_paragraph_and_file():
    p, pf = prompts.build(240, 400000, 2 << 30, "P")
    for arm in ("B", "N"):
        a, af = prompts.build(240, 400000, 2 << 30, arm)
        assert af == {} and a.replace(prompts.EXTRA[arm], "") == p
    s, sf = prompts.build(240, 400000, 2 << 30, skill_text="SKILLTEXT")
    assert sf == {"method.md": "SKILLTEXT"} and s.replace(prompts.EXTRA["SKILL"], "") == p
    assert "SKILLTEXT" not in s and "/home" not in p and "/tmp/" not in p


def test_token_budget_stops_a_model_that_never_stops(env):
    result, model = solve(env, [call("score")], token_budget=5000, usage=(900, 100))
    assert result["status"] == "tokens"
    assert result["tokens_used"] <= 5000, result
    assert result["tokens_used"] >= 3000          # and it was allowed to use most of it
    assert all(r["max_tokens"] >= 64 for r in model.requests)


def test_token_budget_holds_when_context_grows_every_turn(env):
    """Prompt tokens grow each call, as in a real conversation. The loop must
    refuse the call that would overrun, not notice afterwards."""
    state = {"n": 0}
    def step(messages):
        state["n"] += 1
        chars = sum(len(json.dumps(m)) for m in messages)
        return (call("bash", command="echo %s" % ("x" * 600)), chars // 4, 50, None)
    result, model = solve(env, [step], token_budget=20000)
    assert result["status"] == "tokens"
    assert result["tokens_used"] <= 20000, result
    assert result["turns"] >= 5


def test_per_call_limit_never_exceeds_what_is_left(env):
    result, model = solve(env, [call("score")], token_budget=3000, usage=(500, 1), per_call_max_tokens=8000)
    used = 0
    for r in model.requests:
        assert r["max_tokens"] <= 3000 - used
        used += 501


def test_turn_limit(env):
    result, model = solve(env, [call("score")], max_turns=4)
    assert result["status"] == "turns" and result["turns"] == 4 and len(model.requests) == 4


def test_cpu_exhaustion_refuses_bash_but_not_write_or_score(env):
    content, _ = better_solution()
    result, model = solve(env, [call("bash", command=BURN % 60), call("bash", command="echo again > proof"),
                                call("write_file", path="solution.txt", content=content), call("score"), say("ok")])
    out = model.tool_results()
    assert "[killed: CPU budget spent]" in out[0]
    assert "REFUSED" in out[1] and not os.path.exists(os.path.join(env.workdir, "proof"))
    assert out[2].startswith("wrote ") and out[3].startswith("SCORE ")
    assert 3.0 <= result["cpu_used_s"] <= 3.5 and result["valid"]
    assert all("[cpu: " in o and "| tokens: " in o for o in out)


@pytest.mark.parametrize("message", [
    {"role": "assistant", "content": None, "tool_calls": [{"id": "x", "type": "function", "function": {"name": "bash", "arguments": "{not json"}}]},
    {"role": "assistant", "content": None, "tool_calls": [{"id": "x", "type": "function", "function": {"name": "bash", "arguments": "[1,2]"}}]},
    {"role": "assistant", "content": None, "tool_calls": [{"id": "x", "type": "function", "function": {"name": "bash", "arguments": "{}"}}]},
    {"role": "assistant", "content": None, "tool_calls": [{"id": "x", "type": "function", "function": {"name": "bash", "arguments": json.dumps({"command": 5})}}]},
    {"role": "assistant", "content": None, "tool_calls": [{"id": "x", "type": "function", "function": {"name": "bash", "arguments": json.dumps({"command": "echo", "timeout_s": -1})}}]},
    {"role": "assistant", "content": None, "tool_calls": [{"id": "x", "type": "function", "function": {"name": "rm_rf", "arguments": "{}"}}]},
    {"role": "assistant", "content": None, "tool_calls": [{"id": "x", "type": "function", "function": {"name": "write_file", "arguments": json.dumps({"path": "a"})}}]},
    {"role": "assistant", "content": None, "tool_calls": [{"id": "x", "type": "function", "function": {"name": "write_file", "arguments": json.dumps({"path": ["a"], "content": "x"})}}]},
    {"role": "assistant", "content": None, "tool_calls": [{"id": "x", "type": "function", "function": {"name": "score", "arguments": json.dumps({"path": 7})}}]},
    {"role": "assistant", "content": None, "tool_calls": [{"id": "x", "type": "function", "function": {"name": "score", "arguments": json.dumps({"path": "../ledger.jsonl"})}}]},
])
def test_bad_tool_calls_get_an_error_back_and_the_run_continues(env, message):
    result, model = solve(env, [message, say("done")])
    assert result["status"] == "finished" and result["turns"] == 2
    out = model.tool_results()
    assert len(out) == 1 and (out[0].startswith("ERROR") or out[0].startswith("INVALID")), out
    assert env.ledger.used_s == 0


@pytest.mark.parametrize("message", [
    {"role": "assistant", "content": None, "tool_calls": "bash"},
    {"role": "assistant", "content": None, "tool_calls": [{"type": "function", "function": {"name": "bash", "arguments": "{}"}}]},
    {"role": "assistant", "content": None, "tool_calls": [{"id": "x", "type": "function"}]},
    {"role": "assistant", "content": None, "tool_calls": [None]},
])
def test_structurally_broken_tool_calls_do_not_crash_the_loop(env, message):
    result, model = solve(env, [message, say("done")])
    assert result["status"] == "finished" and result["turns"] == 2
    assert "malformed" in model.requests[1]["messages"][-1]["content"]


def test_cut_off_reply_is_not_mistaken_for_finishing(env):
    result, model = solve(env, [(say("I will now"), 100, 20, "length"), call("score"), say("done")])
    assert result["status"] == "finished" and result["turns"] == 3
    assert "cut off" in model.requests[1]["messages"][-1]["content"]


def test_several_tool_calls_in_one_message_run_in_order(env):
    msg = {"role": "assistant", "content": None, "tool_calls": [
        {"id": "a", "type": "function", "function": {"name": "write_file", "arguments": json.dumps({"path": "n.txt", "content": "1"})}},
        {"id": "b", "type": "function", "function": {"name": "bash", "arguments": json.dumps({"command": "cat n.txt; echo 2 > n.txt"})}},
        {"id": "c", "type": "function", "function": {"name": "bash", "arguments": json.dumps({"command": "cat n.txt"})}}]}
    result, model = solve(env, [msg, say("done")])
    tools = [m for m in model.requests[1]["messages"] if m["role"] == "tool"]
    assert [t["tool_call_id"] for t in tools] == ["a", "b", "c"]
    assert tools[1]["content"].startswith("1\n") and tools[2]["content"].startswith("2\n")


@pytest.mark.parametrize("path", ["../ledger.jsonl", "../transcript.jsonl", "ABS", "a/../../x", "", ".", "x\0y", "a//b"])
def test_write_file_rejects_paths_outside_work(env, path, tmp_path):
    # Targets are throwaway files only: if the code under test regresses,
    # this test must fail, not damage the machine it runs on.
    victim = tmp_path / "victim_abs.txt"
    victim.write_text("original")
    if path == "ABS":
        path = str(victim)
    env.bash("true")
    ledger = os.path.join(env.run_dir, "ledger.jsonl")
    before = open(ledger).read()
    r = env.write_file(path, "pwned")
    assert r["ok"] is False
    assert victim.read_text() == "original"
    assert open(ledger).read() == before
    assert sorted(set(os.listdir(env.run_dir)) - {"staging"}) == ["ledger.jsonl", "work"]
    assert not os.path.exists(os.path.join(os.path.dirname(env.run_dir), "x"))


def test_write_file_through_a_planted_symlink_stays_inside_the_sandbox(env, tmp_path):
    """The solver points names in /work at host files. Writing 'through' them
    must not touch the host: the harness never opens solver paths itself.
    Every target is a throwaway file under tmp_path."""
    victim = tmp_path / "victim.txt"
    victim.write_text("original"); os.chmod(victim, 0o666)
    vdir = tmp_path / "victim_dir"
    vdir.mkdir(); os.chmod(vdir, 0o777)
    (vdir / "inner.txt").write_text("original"); os.chmod(vdir / "inner.txt", 0o666)
    ledger = os.path.join(env.run_dir, "ledger.jsonl")
    env.bash("ln -s %s link_abs; ln -s ../ledger.jsonl link_rel; ln -s %s vdir; ln -s .. up" % (victim, vdir))
    before = open(ledger).read()
    results = [env.write_file(p, "pwned") for p in
               ("link_abs", "link_rel", "vdir/inner.txt", "vdir/new.txt", "up/ledger.jsonl", "up/escape.txt")]
    assert victim.read_text() == "original"
    assert (vdir / "inner.txt").read_text() == "original" and sorted(os.listdir(vdir)) == ["inner.txt"]
    assert open(ledger).read() == before
    assert not os.path.exists(os.path.join(env.run_dir, "escape.txt"))
    assert [r["ok"] for r in results] == [False] * 6, results


def test_write_file_creates_directories_and_is_owned_by_the_solver(env):
    assert env.write_file("a/b/c.py", "print(41 + 1)\n") == {"ok": True, "bytes": 14}
    r = env.bash("python3 a/b/c.py; stat -c %u a/b/c.py; echo more >> a/b/c.py && echo appended")
    assert r["output"].split() == ["42", "61234", "appended"]


def test_write_file_is_free_and_size_capped(env):
    assert env.write_file("big", "x" * (1 << 20))["ok"] is True
    assert env.write_file("big2", "x" * ((1 << 20) + 1))["ok"] is False
    assert not os.path.exists(os.path.join(env.workdir, "big2"))
    assert env.ledger.used_s == 0
    assert not os.path.exists(os.path.join(env.run_dir, "staging", "content"))


def test_write_file_handles_awkward_text(env):
    text = "tab\there\nquote ' \" back\\slash $HOME `id` ünïcödé   \r\n end"
    assert env.write_file("odd name $(id).txt", text)["ok"]
    assert open(os.path.join(env.workdir, "odd name $(id).txt"), newline="").read() == text


def test_transcript_records_everything_and_is_out_of_reach(env):
    result, model = solve(env, [call("bash", command="cat /work/../transcript.jsonl; find / -name 'transcript*' -not -path '/usr/*' 2>/dev/null; echo end"),
                                say("done")])
    assert "transcript" not in model.tool_results()[0].replace("cat: /work/../transcript.jsonl", "")
    events = [json.loads(l) for l in open(os.path.join(env.run_dir, "transcript.jsonl"))]
    kinds = [e["kind"] for e in events]
    assert kinds == ["message", "message", "config", "usage", "message", "message", "usage", "message", "result"]
    assert events[-1]["status"] == "finished" and events[-1]["tokens_used"] == 240
    assert events[-1]["served_models"] == ["scripted-1"]


def test_token_counts_are_the_providers_numbers(env):
    result, _ = solve(env, [(call("score"), 1234, 56, None), (say("done"), 2000, 7, None)])
    assert (result["prompt_tokens"], result["completion_tokens"], result["tokens_used"]) == (3234, 63, 3297)
