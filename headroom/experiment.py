"""Plan, run and collect a set of solver runs.

    python3 -m headroom.experiment plan    SPEC.json  ROOT
    sudo env "PATH=$PATH" HEADROOM_API_KEY=... python3 -m headroom.experiment run PHASE ROOT [--jobs N]
    python3 -m headroom.experiment collect PHASE ROOT

ROOT/runs/PHASE/wNNN/ holds each run; nothing there says which arm it is.
ROOT/hidden/PHASE/ holds the frozen spec, the map from run to (task, arm,
repetition) and the attempt log. Solvers never see ROOT/hidden.

A spec is a JSON object:
    phase       name of this set of runs
    seed        integer; fixes run names and run order
    tasks_dir   directory of task directories
    tasks       list of task names
    arms        {"P": {}, "N": {"extra": "N"}, "S1": {"skill": "skills/kill-loop.md"}}
    reps        repetitions of every (task, arm) cell
    cpu_s, tokens, max_turns          budgets per run
    model       {"base_url": ..., "model": ..., "temperature": null, "seed": null, "extra_body": {}}
    void_retries   how often a run voided by a service or sandbox failure is repeated (default 2)

Runs are ordered in blocks: one block is one repetition of one task with
every arm, in random order. Runs start in that order, so a stop at any point
leaves the arms balanced up to the blocks that were in progress.
"""
import argparse
import csv
import hashlib
import json
import os
import random
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

from .models import OpenAIChat
from .solve import run_one

SPEC_KEYS = {"phase", "seed", "tasks_dir", "tasks", "arms", "reps", "cpu_s", "tokens", "max_turns", "model",
             "void_retries", "per_call_max_tokens", "billed_cap", "mem_gb"}
EXTRAS = {"P", "B", "N"}


def _paths(root, phase):
    return os.path.join(root, "runs", phase), os.path.join(root, "hidden", phase)


def check_spec(spec):
    unknown = set(spec) - SPEC_KEYS
    if unknown:
        raise ValueError("unknown spec keys: %s" % sorted(unknown))
    for k in ("phase", "seed", "tasks_dir", "tasks", "arms", "reps", "cpu_s", "tokens", "max_turns", "model"):
        if k not in spec:
            raise ValueError("spec is missing %r" % k)
    if not str(spec["phase"]).replace("-", "").replace("_", "").isalnum():
        raise ValueError("phase must be a plain name")
    if not spec["tasks"] or len(set(spec["tasks"])) != len(spec["tasks"]):
        raise ValueError("tasks must be a non-empty list without repeats")
    if not spec["arms"] or int(spec["reps"]) < 1:
        raise ValueError("need at least one arm and one repetition")
    for name, arm in spec["arms"].items():
        if set(arm) - {"extra", "skill"} or ("extra" in arm and "skill" in arm):
            raise ValueError("arm %r: give nothing, 'extra' or 'skill'" % name)
        if "extra" in arm and arm["extra"] not in EXTRAS:
            raise ValueError("arm %r: unknown extra %r" % (name, arm["extra"]))
        if "skill" in arm and not os.path.isfile(arm["skill"]):
            raise ValueError("arm %r: skill file not found: %s" % (name, arm["skill"]))
    for t in spec["tasks"]:
        for f in ("problem.md", "verify.py", "baseline.txt"):
            if not os.path.isfile(os.path.join(spec["tasks_dir"], t, f)):
                raise ValueError("task %r lacks %s" % (t, f))


def plan(spec, root):
    """Freeze a spec into a hidden map and a run order. Creates no run."""
    check_spec(spec)
    runs_dir, hidden = _paths(root, spec["phase"])
    if os.path.exists(hidden) or os.path.exists(runs_dir):
        raise FileExistsError("phase %r already exists under %s" % (spec["phase"], root))
    rng = random.Random(spec["seed"])
    arms = sorted(spec["arms"])
    blocks = [(t, r) for t in spec["tasks"] for r in range(int(spec["reps"]))]
    rng.shuffle(blocks)
    cells = []
    for t, r in blocks:
        order = arms[:]
        rng.shuffle(order)
        cells += [(t, a, r) for a in order]
    ids = ["w%03d" % i for i in range(1, len(cells) + 1)]
    rng.shuffle(ids)            # a run's name says nothing about its place or arm
    frozen = dict(spec)
    frozen["skills"] = {a: open(v["skill"]).read() for a, v in spec["arms"].items() if "skill" in v}
    text = json.dumps(frozen, sort_keys=True)
    plan_ = {"spec_sha256": hashlib.sha256(text.encode()).hexdigest(),
             "order": ids,
             "map": {i: {"task": t, "arm": a, "rep": r, "block": "%s/%d" % (t, r)} for i, (t, a, r) in zip(ids, cells)}}
    os.makedirs(hidden, mode=0o700)
    os.makedirs(runs_dir, mode=0o700)
    for name, obj in (("spec.json", frozen), ("map.json", plan_)):
        with open(os.path.join(hidden, name), "w") as f:
            json.dump(obj, f, indent=1, sort_keys=True)
    return plan_


def _load(root, phase):
    runs_dir, hidden = _paths(root, phase)
    spec = json.load(open(os.path.join(hidden, "spec.json")))
    plan_ = json.load(open(os.path.join(hidden, "map.json")))
    if hashlib.sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest() != plan_["spec_sha256"]:
        raise ValueError("spec.json was changed after planning")
    return spec, plan_, runs_dir, hidden


def _attempts(hidden):
    """Run name -> list of attempts recorded so far."""
    out = {}
    path = os.path.join(hidden, "attempts.jsonl")
    if os.path.exists(path):
        for line in open(path):
            e = json.loads(line)
            out.setdefault(e["run"], []).append(e)
    return out


def _attempt_dir(runs_dir, run, n):
    # Attempt 0 is wNNN, later ones wNNNb, wNNNc: still nothing about the arm.
    return os.path.join(runs_dir, run + ("" if n == 0 else chr(ord("a") + n)))


def run(root, phase, key, jobs=1, limit=None, model_factory=None, log=print):
    """Execute every run that has no completed attempt yet, in planned
    order. Safe to stop and start again."""
    spec, plan_, runs_dir, hidden = _load(root, phase)
    retries = int(spec.get("void_retries", 2))
    done = _attempts(hidden)
    lock = threading.Lock()
    m = spec["model"]

    def make_model():
        if model_factory:
            return model_factory()
        return OpenAIChat(m["base_url"], m["model"], key, temperature=m.get("temperature"),
                          seed=m.get("seed"), extra_body=m.get("extra_body"))

    def one(name):
        cell = plan_["map"][name]
        arm = spec["arms"][cell["arm"]]
        result = None
        with lock:
            n = len(done.get(name, []))
        while n <= retries:
            d = _attempt_dir(runs_dir, name, n)
            if os.path.exists(d):       # an attempt the harness died in: it counts, as void
                result = {"status": "void", "error": "harness stopped during this attempt"}
            else:
                result = run_one(os.path.join(spec["tasks_dir"], cell["task"]), d, make_model(),
                                 spec["cpu_s"], spec["tokens"], arm.get("extra", "P"),
                                 spec["skills"].get(cell["arm"]), int(float(spec.get("mem_gb", 2)) * (1 << 30)),
                                 spec["max_turns"], spec.get("per_call_max_tokens", 32000), spec.get("billed_cap"))
            entry = {"run": name, "attempt": n, "dir": os.path.basename(d), "status": result["status"],
                     "error": result.get("error"), "t": time.time()}
            with lock:
                done.setdefault(name, []).append(entry)
                with open(os.path.join(hidden, "attempts.jsonl"), "a") as f:
                    f.write(json.dumps(entry) + "\n")
            log("%s attempt %d: %s" % (name, n, result["status"]))
            if result["status"] != "void":
                break
            n += 1
        return result

    todo = [name for name in plan_["order"]
            if not any(a["status"] != "void" for a in done.get(name, []))
            and len(done.get(name, [])) <= retries]
    if limit is not None:
        todo = todo[:limit]
    # Runs start in planned order, `jobs` at a time, so a stop leaves at most
    # `jobs` runs of the current blocks unfinished.
    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        list(pool.map(one, todo))
    return len(todo)


def collect(root, phase):
    """One row per planned run: the last attempt's outcome, or 'pending'."""
    spec, plan_, runs_dir, hidden = _load(root, phase)
    done = _attempts(hidden)
    rows = []
    for name in sorted(plan_["map"]):
        cell = plan_["map"][name]
        tries = done.get(name, [])
        row = {"phase": phase, "run": name, "task": cell["task"], "arm": cell["arm"], "rep": cell["rep"],
               "attempts": len(tries), "status": "pending", "valid": "", "score": "", "best_score": "", "turns": "",
               "tokens_used": "", "billed_tokens": "", "cpu_s": ""}
        if tries:
            last = tries[-1]
            row["status"] = last["status"]
            rp = os.path.join(runs_dir, last["dir"], "result.json")
            if last["status"] != "void" and os.path.exists(rp):
                r = json.load(open(rp))
                row.update(valid=int(bool(r["valid"])), score=r["score"] if r["valid"] else "",
                           best_score=r.get("best_score") or "",
                           turns=r["turns"], tokens_used=r["tokens_used"], billed_tokens=r["billed_tokens"],
                           cpu_s=round(r["cpu_used_s"], 1))
        rows.append(row)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(prog="headroom.experiment")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("plan"); p.add_argument("spec"); p.add_argument("root")
    p = sub.add_parser("run"); p.add_argument("phase"); p.add_argument("root")
    p.add_argument("--jobs", type=int, default=1); p.add_argument("--limit", type=int)
    p.add_argument("--key-env", default="HEADROOM_API_KEY")
    p = sub.add_parser("collect"); p.add_argument("phase"); p.add_argument("root")
    a = ap.parse_args(argv)
    if a.cmd == "plan":
        pl = plan(json.load(open(a.spec)), a.root)
        print("planned %d runs" % len(pl["order"]))
    elif a.cmd == "run":
        key = os.environ.get(a.key_env)
        if not key:
            ap.error("set %s to the API key" % a.key_env)
        print("ran %d" % run(a.root, a.phase, key, a.jobs, a.limit))
    else:
        rows = collect(a.root, a.phase)
        w = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
