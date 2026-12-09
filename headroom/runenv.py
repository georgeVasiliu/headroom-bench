"""One solver run: a work directory, a CPU budget, and the two things a
solver can do with them: run a shell command (charged) and score a file with
the master verifier (free)."""
import hashlib
import os
import re
import shutil
import stat
from fractions import Fraction

from .ledger import Ledger
from .sandbox import Sandbox

MIN_CPU_S = 0.5          # below this, commands are refused
MAX_WRITE_BYTES = 1 << 20
MAX_SOLUTION_BYTES = 16 << 20
_WRITER = ("import os, shutil, sys\n"
           "dst = sys.argv[1]\n"
           "os.makedirs(os.path.dirname(dst), exist_ok=True)\n"
           "shutil.copyfile('/in/content', dst)\n")
SCORE_CPU_S = 60.0
SCORE_WALL_S = 300.0
_SCORE = re.compile(r"^SCORE (\S+)\s*$")


def _chown_tree(path, uid, gid):
    os.lchown(path, uid, gid)
    for d, dirs, files in os.walk(path):
        for name in dirs + files:
            os.lchown(os.path.join(d, name), uid, gid)


class RunEnv:
    def __init__(self, run_dir, task_dir, cpu_budget_s, sandbox=None,
                 wall_factor=12.0, wall_slack_s=30.0,
                 score_cpu_s=SCORE_CPU_S, score_wall_s=SCORE_WALL_S):
        self.run_dir = os.path.realpath(run_dir)
        self.task_dir = os.path.realpath(task_dir)
        self.workdir = os.path.join(self.run_dir, "work")
        self.sandbox = sandbox or Sandbox()
        self.ledger = Ledger(os.path.join(self.run_dir, "ledger.jsonl"), cpu_budget_s)
        self.wall_factor, self.wall_slack_s = wall_factor, wall_slack_s
        self.score_cpu_s, self.score_wall_s = score_cpu_s, score_wall_s
        self.best = None            # best valid checkpoint so far: {"score", "raw"}
        self._seen = None           # digest of the last solution.txt checkpointed

    @classmethod
    def create(cls, run_dir, task_dir, cpu_budget_s, extra_files=None, **kw):
        """Make a fresh run directory from a task directory holding
        problem.md, verify.py and baseline.txt. extra_files maps a file name
        in the work directory to its text (for example an arm's method.md)."""
        os.makedirs(run_dir, mode=0o700)
        env = cls(run_dir, task_dir, cpu_budget_s, **kw)
        os.mkdir(env.workdir)
        for name in ("problem.md", "verify.py"):
            shutil.copyfile(os.path.join(env.task_dir, name), os.path.join(env.workdir, name))
        shutil.copyfile(os.path.join(env.task_dir, "baseline.txt"), os.path.join(env.workdir, "solution.txt"))
        for name, text in (extra_files or {}).items():
            if os.path.basename(name) != name or name.startswith("."):
                raise ValueError("bad extra file name: %r" % name)
            with open(os.path.join(env.workdir, name), "w") as f:
                f.write(text)
        _chown_tree(env.workdir, env.sandbox.uid, env.sandbox.gid)
        return env

    def bash(self, command, wall_s=None):
        """Run a shell command in the work directory, charged to the budget."""
        remaining = self.ledger.remaining_s
        if remaining < MIN_CPU_S:
            return {"refused": True, "output": "", "rc": None, "cpu_s": 0.0, "killed": None,
                    "used_s": self.ledger.used_s, "remaining_s": remaining}
        wall_cap = remaining * self.wall_factor + self.wall_slack_s
        wall = wall_cap if wall_s is None else min(float(wall_s), wall_cap)
        i = self.ledger.begin(remaining, command[:200])
        r = self.sandbox.run(["/bin/bash", "-c", command], self.workdir, cpu_s=remaining, wall_s=wall)
        self.ledger.end(i, r.cpu_s, rc=r.rc, killed=r.killed, wall_s=round(r.wall_s, 3))
        return {"refused": False, "output": r.output, "rc": r.rc, "cpu_s": r.cpu_s, "killed": r.killed,
                "used_s": self.ledger.used_s, "remaining_s": self.ledger.remaining_s}

    @staticmethod
    def _rel(path):
        """Solvers think in sandbox paths. '/work/x' means 'x'."""
        return path[len("/work/"):] if isinstance(path, str) and path.startswith("/work/") else path

    @staticmethod
    def _bad_path(relpath):
        return (not isinstance(relpath, str) or not relpath or relpath.startswith("/") or "\0" in relpath
                or any(p in ("", ".", "..") for p in relpath.split("/")))

    def write_file(self, relpath, content):
        """Write text to a file under the work directory. Free of charge, and
        still available when the CPU budget is spent. The write happens
        inside the sandbox as the solver, so a symlink planted in the work
        directory cannot make the harness write anywhere else."""
        relpath = self._rel(relpath)
        if self._bad_path(relpath):
            return {"ok": False, "error": "bad path: the file must be inside /work"}
        if not isinstance(content, str):
            return {"ok": False, "error": "content must be text"}
        data = content.encode("utf-8", "surrogatepass")
        if len(data) > MAX_WRITE_BYTES:
            return {"ok": False, "error": "content too large (limit %d bytes)" % MAX_WRITE_BYTES}
        staging = os.path.join(self.run_dir, "staging")
        os.makedirs(staging, mode=0o700, exist_ok=True)
        src = os.path.join(staging, "content")
        with open(src, "wb") as f:
            f.write(data)
        os.chmod(src, 0o644)
        try:
            r = self.sandbox.run(["python3", "-I", "-c", _WRITER, "/work/" + relpath], self.workdir,
                                 cpu_s=10.0, wall_s=60.0, ro_binds=[(src, "/in/content")])
        finally:
            os.unlink(src)
        if r.rc != 0 or r.killed:
            last = r.output.strip().splitlines()[-1] if r.output.strip() else "write failed"
            return {"ok": False, "error": last[:300]}
        return {"ok": True, "bytes": len(data)}

    def score(self, relpath="solution.txt"):
        """Score a file in the work directory with the task's own verifier,
        not the copy the solver can edit. Free of charge."""
        relpath = self._rel(relpath)
        if self._bad_path(relpath):
            return {"valid": False, "score": None, "raw": "INVALID bad path"}
        return self._verify("/work/" + relpath)

    def _verify(self, path, binds=()):
        # -I: no user site-packages, no PYTHON* variables, no script or working
        # directory on sys.path. Without it a solver can plant code under
        # /work that runs inside the verifier and prints any score it likes.
        r = self.sandbox.run(
            ["python3", "-I", "/task/verify.py", path], self.workdir,
            cpu_s=self.score_cpu_s, wall_s=self.score_wall_s, work_ro=True,
            ro_binds=[(os.path.join(self.task_dir, "verify.py"), "/task/verify.py"), *binds])
        first = r.output.strip().splitlines()[0] if r.output.strip() else ""
        m = _SCORE.match(first) if r.killed is None and r.rc == 0 else None
        if not m:
            return {"valid": False, "score": None, "raw": r.output[:500] or "INVALID no output"}
        return {"valid": True, "score": m.group(1), "raw": first}

    def checkpoint(self):
        """Copy solution.txt out of the solver's reach, score the copy, and
        keep it as best_solution.txt if it beats every earlier checkpoint.
        Returns the best so far (None if no checkpoint was ever valid).

        The harness reads the file itself, so it must be a regular file
        directly in the work directory: a symlink, FIFO or oversized file is
        skipped. What is scored is the copy, so what is kept is what scored."""
        try:
            fd = os.open(os.path.join(self.workdir, "solution.txt"), os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
        except OSError:
            return self.best
        try:
            if not stat.S_ISREG(os.fstat(fd).st_mode):
                return self.best
            with os.fdopen(os.dup(fd), "rb") as f:
                data = f.read(MAX_SOLUTION_BYTES + 1)
        finally:
            os.close(fd)
        digest = hashlib.sha256(data).digest()
        if len(data) > MAX_SOLUTION_BYTES or digest == self._seen:
            return self.best
        self._seen = digest
        cand = os.path.join(self.run_dir, "candidate.txt")
        with open(cand, "wb") as f:
            f.write(data)
        os.chmod(cand, 0o644)
        r = self._verify("/task/solution.txt", [(cand, "/task/solution.txt")])
        try:
            better = r["valid"] and (self.best is None or Fraction(r["score"]) > Fraction(self.best["score"]))
        except ValueError:
            better = False
        if better:
            os.replace(cand, os.path.join(self.run_dir, "best_solution.txt"))
            self.best = {"score": r["score"], "raw": r["raw"]}
        else:
            os.unlink(cand)
        return self.best
