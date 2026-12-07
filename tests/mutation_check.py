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
 ("score path not validated", "headroom/runenv.py", 'if relpath.startswith("/") or not relpath or any(p in ("", ".", "..") for p in parts) or "\\0" in relpath:', "if False:"),
 ("verifier not isolated (-I)", "headroom/runenv.py", '["python3", "-I", "/task/verify.py"', '["python3", "/task/verify.py"'),
 ("score uses solver's verify.py", "headroom/runenv.py", '"-I", "/task/verify.py", "/work/" + relpath]', '"-I", "/work/verify.py", "/work/" + relpath]'),
 ("workdir writable during scoring", "headroom/runenv.py", "work_ro=True,", "work_ro=False,"),
 ("pid limit fallback removed too", "headroom/sandbox.py", '"rlimit_nproc": None if cg.pids_enforced else self.pids,', '"rlimit_nproc": None,'),
 ("memory limit fallback removed too", "headroom/sandbox.py", '"rlimit_as": None if cg.mem_enforced else self.mem_bytes,', '"rlimit_as": None,'),
 ("ledger kept inside the work directory", "headroom/runenv.py", 'os.path.join(self.run_dir, "ledger.jsonl")', 'os.path.join(self.run_dir, "work", "ledger.jsonl")'),
 ("daemons not killed at command end", "headroom/_init.py", "            code = os.waitstatus_to_exitcode(status)\n            if code < 0:\n                code = 128 - code\n            break\n", "            code = os.waitstatus_to_exitcode(status)\n            if code < 0:\n                code = 128 - code\n"),
 ("output not capped", "headroom/sandbox.py", "            self.tail = (self.tail + data)[-self.half:]", "            self.tail = self.tail + data"),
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
