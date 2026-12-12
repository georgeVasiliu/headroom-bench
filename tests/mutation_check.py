"""Mutation check: weaken the harness in one way at a time and confirm the
test suite fails. A mutation that survives means the tests do not cover that
rule. Run as root from the repository root:

    sudo env "PATH=$PATH" python3 tests/mutation_check.py [substring ...]

With arguments, only mutations whose name contains one of them are run.
Takes several minutes. Exit status is the number of survivors.
"""
import os
import shutil
import subprocess
import sys
import tempfile

SRC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MUTATIONS = [
 ("no network namespace", "headroom/_init.py", " | os.CLONE_NEWNET", ""),
 ("no PID namespace", "headroom/_init.py", "os.CLONE_NEWPID | ", ""),
 ("stay root", "headroom/_init.py", "        drop_privileges(cfg)\n", ""),
 ("no pivot_root (host root visible)", "headroom/_init.py", "        build_root(cfg)\n", ""),
 ("root fs left writable", "headroom/_init.py", '    mount(None, "/", None, MS_REMOUNT | MS_RDONLY | MS_NOSUID | MS_NODEV)\n', ""),
 ("no no_new_privs", "headroom/_init.py", '    _check(libc.prctl(PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0), "no_new_privs")\n', ""),
 ("host env inherited", "headroom/sandbox.py", '"env": dict(DEFAULT_ENV if env is None else env)', '"env": dict(os.environ)'),
 ("child never joins cgroup", "headroom/_init.py", '        for pf in cfg["procs_files"]:\n            with open(pf, "w") as f:\n                f.write(str(os.getpid()))\n', ""),
 ("cpu limit not enforced", "headroom/sandbox.py", "if cg.usage() >= cpu_s:", "if False:"),
 ("wall limit not enforced", "headroom/sandbox.py", "elif time.monotonic() - t0 >= wall_s:", "elif False:"),
 ("no memory limit", "headroom/cgroup.py", "            if mem_bytes:\n", "            if False:\n"),
 ("no pids limit", "headroom/cgroup.py", "            if pids:\n", "            if False:\n"),
 ("stdin left open to harness", "headroom/sandbox.py", "stdin=subprocess.DEVNULL,", "stdin=None,"),
 ("ledger ignores crashed command", "headroom/ledger.py", "            self._used += limit\n", ""),
 ("budget not checked before run", "headroom/runenv.py", "if remaining < MIN_CPU_S:", "if False:"),
 ("paths not validated", "headroom/runenv.py", "                or any(p in (\"\", \".\", \"..\") for p in relpath.split(\"/\")))", "                or False)"),
 ("verifier not isolated (-I)", "headroom/runenv.py", '["python3", "-I", "/task/verify.py"', '["python3", "/task/verify.py"'),
 ("score uses solver's verify.py", "headroom/runenv.py", '"-I", "/task/verify.py", "/work/" + relpath]', '"-I", "/work/verify.py", "/work/" + relpath]'),
 ("workdir writable during scoring", "headroom/runenv.py", "work_ro=True,", "work_ro=False,"),
 ("pid limit fallback removed too", "headroom/sandbox.py", '"rlimit_nproc": None if cg.pids_enforced else self.pids,', '"rlimit_nproc": None,'),
 ("memory limit fallback removed too", "headroom/sandbox.py", '"rlimit_as": None if cg.mem_enforced else self.mem_bytes,', '"rlimit_as": None,'),
 ("ledger kept inside the work directory", "headroom/runenv.py", 'os.path.join(self.run_dir, "ledger.jsonl")', 'os.path.join(self.run_dir, "work", "ledger.jsonl")'),
 ("daemons not killed at command end", "headroom/_init.py", "            code = os.waitstatus_to_exitcode(status)\n            if code < 0:\n                code = 128 - code\n            break\n", "            code = os.waitstatus_to_exitcode(status)\n            if code < 0:\n                code = 128 - code\n"),
 ("token budget not enforced", "headroom/agent.py", "            if allowance < MIN_COMPLETION:\n", "            if False:\n"),
 ("next addition ignored in the token check", "headroom/agent.py", "allowance = self.token_budget - self.tokens_used - fresh_est", "allowance = self.token_budget - self.tokens_used"),
 ("per-call limit not bounded by what is left", "headroom/agent.py", "max_tokens=min(self.per_call_max_tokens, allowance))", "max_tokens=self.per_call_max_tokens)"),
 ("turn limit not enforced", "headroom/agent.py", "            if self.turns >= self.max_turns:\n", "            if False:\n"),
 ("first-time prompt tokens not counted", "headroom/agent.py", "            self.fresh_prompt_tokens += fresh\n", ""),
 ("re-read tokens charged to the budget", "headroom/agent.py", "max(0, c.prompt_tokens - last_prompt - last_completion)", "c.prompt_tokens"),
 ("fresh count allowed to go negative", "headroom/agent.py", "max(0, c.prompt_tokens - last_prompt - last_completion)", "(c.prompt_tokens - last_prompt - last_completion)"),
 ("billed cap not enforced", "headroom/agent.py", "            if self.billed_cap is not None and self.billed_tokens + prompt_est > self.billed_cap:\n", "            if False:\n"),
 ("/work prefix lets a path escape", "headroom/runenv.py", 'return path[len("/work/"):] if isinstance(path, str) and path.startswith("/work/") else path', 'return path[len("/work"):].lstrip("/") if isinstance(path, str) and path.startswith("/work") else path'),
 ("cut-off reply treated as finished", "headroom/agent.py", '                if c.finish_reason == "length":', "                if False:"),
 ("transcript kept inside the work directory", "headroom/agent.py", 'os.path.join(env.run_dir, "transcript.jsonl")', 'os.path.join(env.workdir, "transcript.jsonl")'),
 ("final score taken before the last write", "headroom/agent.py", '        final = self.env.score("solution.txt")\n        result = {', '        result = {'),
 ("write_file done by the harness on the host", "headroom/runenv.py", '            r = self.sandbox.run(["python3", "-I", "-c", _WRITER, "/work/" + relpath], self.workdir,\n                                 cpu_s=10.0, wall_s=60.0, ro_binds=[(src, "/in/content")])', '            import types\n            dst = os.path.join(self.workdir, relpath)\n            os.makedirs(os.path.dirname(dst), exist_ok=True)\n            shutil.copyfile(src, dst)\n            r = types.SimpleNamespace(rc=0, killed=None, output="")'),
 ("write size not capped", "headroom/runenv.py", "        if len(data) > MAX_WRITE_BYTES:\n", "        if False:\n"),
 ("usage not validated", "headroom/models.py", "        if not (isinstance(p, int) and isinstance(c, int)) or isinstance(p, bool) or isinstance(c, bool) or p < 0 or c < 0:\n", "        if False:\n"),
 ("key not scrubbed from errors", "headroom/models.py", '        return text.replace(self._key, "[key]") if self._key else text', "        return text"),
 ("hopeless requests retried", "headroom/models.py", "                if e.code in self.RETRY_STATUS:\n", "                if True:\n"),
 ("no backoff between retries", "headroom/models.py", "                self._sleep(min(60.0, 2.0 ** attempt))\n", "                pass\n"),
 ("void run reported as success", "headroom/solve.py", 'code = 2 if result["status"] == "void" else 0', "code = 0"),
 ("arm written into the run directory", "headroom/solve.py", '    with open(os.path.join(env.run_dir, "result.json"), "w") as f:\n', '    result["arm"] = arm\n    with open(os.path.join(env.run_dir, "result.json"), "w") as f:\n'),
 ("run names not shuffled", "headroom/experiment.py", "    rng.shuffle(ids)            # a run's name says nothing about its place or arm\n", ""),
 ("arm order fixed within a block", "headroom/experiment.py", "        rng.shuffle(order)\n", ""),
 ("void attempt accepted as a result", "headroom/experiment.py", '            if result["status"] != "void":\n                break\n', "            break\n"),
 ("finished runs repeated on resume", "headroom/experiment.py", '            if not any(a["status"] != "void" for a in done.get(name, []))\n            and len(done.get(name, [])) <= retries]', "            if len(done.get(name, [])) <= retries]"),
 ("void cells retried forever across invocations", "headroom/experiment.py", "            and len(done.get(name, [])) <= retries]", "            and True]"),
 ("spec change after planning not detected", "headroom/experiment.py", '    if hashlib.sha256(json.dumps(spec, sort_keys=True).encode()).hexdigest() != plan_["spec_sha256"]:\n', "    if False:\n"),
 ("first attempt reported instead of last", "headroom/experiment.py", "            last = tries[-1]\n", "            last = tries[0]\n"),
 ("crashed attempt directory reused", "headroom/experiment.py", "            if os.path.exists(d):       # an attempt the harness died in: it counts, as void\n", "            if False:\n"),
 ("every arm given the plain prompt", "headroom/experiment.py", 'spec["cpu_s"], spec["tokens"], arm.get("extra", "P"),', 'spec["cpu_s"], spec["tokens"], "P",'),
 ("output not capped", "headroom/sandbox.py", "            self.tail = (self.tail + data)[-self.half:]", "            self.tail = self.tail + data"),
 ("checkpoint follows symlinks", "headroom/runenv.py", "os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK", "os.O_RDONLY | os.O_NONBLOCK"),
 ("checkpoint reads special files", "headroom/runenv.py", "if not stat.S_ISREG(os.fstat(fd).st_mode):", "if False:"),
 ("checkpoint compares floats", "headroom/runenv.py", 'Fraction(r["score"]) > Fraction(self.best["score"])', 'float(r["score"]) > float(self.best["score"])'),
 ("checkpoint compares strings", "headroom/runenv.py", 'Fraction(r["score"]) > Fraction(self.best["score"])', 'r["score"] > self.best["score"]'),
 ("checkpoint keeps the latest, not the best", "headroom/runenv.py", 'Fraction(r["score"]) > Fraction(self.best["score"])', "True"),
 ("checkpoint has no size limit", "headroom/runenv.py", "if len(data) > MAX_SOLUTION_BYTES or digest == self._seen", "if digest == self._seen"),
 ("checkpoint keeps invalid files", "headroom/runenv.py", 'better = r["valid"] and (', 'better = ('),
 ("no checkpoint before the first turn", "headroom/agent.py", "        status = None\n        self.env.checkpoint()\n", "        status = None\n"),
 ("no checkpoint after each turn", "headroom/agent.py", "            self.env.checkpoint()\n            fresh_est = added", "            fresh_est = added"),
 ("unchanged file scored again", "headroom/runenv.py", " or digest == self._seen", ""),
 ("sign test counts one win too few", "headroom/stats.py", "range(wins, n + 1)", "range(wins + 1, n + 1)"),
 ("sign test keeps ties", "headroom/stats.py", "    d = [x for x in diffs if x != 0]\n    if any(x != x for x in d):", "    d = list(diffs)\n    if any(x != x for x in d):"),
 ("sign test counts losses as wins", "headroom/stats.py", "sum(1 for x in d if x > 0)", "sum(1 for x in d if x != 0)"),
 ("analysis skips Holm", "analysis/confirm.py", 'out[arm]["beats_plain"] = adj <= ALPHA', 'out[arm]["beats_plain"] = out[arm]["p"] <= ALPHA'),
 ("analysis pairs across repetitions", "analysis/confirm.py", "n[(arm, t, rep)] - n[(CONTROL, t, rep)] for a, t, rep in sorted(n)\n             if a == arm and (CONTROL, t, rep) in n", "n[(arm, t, rep)] - n[(CONTROL, t, '0')] for a, t, rep in sorted(n)\n             if a == arm and (CONTROL, t, '0') in n"),
 ("analysis counts void runs", "analysis/confirm.py", 'if r["status"] in ("pending", "void") or', 'if'),
 ("analysis ignores the direction of the mean", "analysis/confirm.py", ' and out[arm]["mean_d"] > 0', ""),
 ("solver sees the whole task directory", "headroom/runenv.py", 'for name in ("problem.md", "verify.py"):', 'for name in ("problem.md", "verify.py", "best_known.txt"):'),
]


def main():
    survivors = 0
    for name, rel, old, new in MUTATIONS:
        if sys.argv[1:] and not any(a in name for a in sys.argv[1:]):
            continue
        d = tempfile.mkdtemp(prefix="headroom-mut-")
        try:
            copy = os.path.join(d, "repo")
            shutil.copytree(SRC, copy, ignore=shutil.ignore_patterns(".git", "__pycache__", ".pytest_cache"))
            path = os.path.join(copy, rel)
            text = open(path).read()
            if text.count(old) != 1:
                print("NOT APPLIED", name)
                survivors += 1
                continue
            open(path, "w").write(text.replace(old, new))
            try:
                r = subprocess.run([sys.executable, "-m", "pytest", "-x", "-q", "-p", "no:cacheprovider", "tests"],
                                   cwd=copy, capture_output=True, text=True, timeout=600)
                caught = r.returncode != 0
                first = next((l for l in r.stdout.splitlines() if l.startswith(("FAILED", "ERROR"))), "")
            except subprocess.TimeoutExpired:
                caught, first = True, "(suite timed out)"
            print("caught  " if caught else "SURVIVED", name, "|", first[:120], flush=True)
            survivors += not caught
        finally:
            shutil.rmtree(d, ignore_errors=True)
    print("survivors:", survivors)
    return survivors


if __name__ == "__main__":
    sys.exit(main())
