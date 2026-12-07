"""Run one command with no network, a private filesystem, no privileges and
exact CPU accounting. See _init.py for how the sandbox is built."""
import json
import os
import selectors
import shutil
import subprocess
import sys
import tempfile
import time
import uuid
from dataclasses import dataclass

from .cgroup import CGroup

_INIT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_init.py")

DEFAULT_ENV = {
    "PATH": "/usr/local/bin:/usr/bin:/bin",
    "HOME": "/work",
    "TMPDIR": "/tmp",
    "LANG": "C.UTF-8",
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
}


class SandboxError(RuntimeError):
    """The sandbox itself failed. Never a statement about the command."""


@dataclass
class Result:
    rc: int            # exit code; 128+N if the command died on signal N; negative if the harness killed it
    output: str        # stdout and stderr interleaved, middle elided beyond the cap
    cpu_s: float       # CPU seconds of every process and thread, from the cgroup
    wall_s: float
    killed: str | None  # None, "cpu", "wall" or "mem"
    cpu_mode: str      # "cgroupv1" or "cgroupv2"
    mem_enforced: bool  # False means only a per-process address-space limit applied
    pids_enforced: bool  # False means only a per-user process limit applied


class _Capture:
    """Keeps the head and the tail of a stream of bytes."""

    def __init__(self, cap):
        self.half = max(1, cap // 2)
        self.head = b""
        self.tail = b""
        self.total = 0

    def add(self, data):
        self.total += len(data)
        room = self.half - len(self.head)
        if room > 0:
            self.head += data[:room]
            data = data[room:]
        if data:
            self.tail = (self.tail + data)[-self.half:]

    def text(self):
        omitted = self.total - len(self.head) - len(self.tail)
        mid = b"\n[... %d bytes omitted ...]\n" % omitted if omitted > 0 else b""
        return (self.head + mid + self.tail).decode("utf-8", "replace")


class Sandbox:
    def __init__(self, uid=61234, gid=61234, mem_bytes=2 << 30, pids=256,
                 tmp_bytes=256 << 20, fsize_bytes=1 << 30, out_bytes=20000,
                 poll_s=0.02, cgroup_force=None):
        self.uid, self.gid = uid, gid
        self.mem_bytes, self.pids = mem_bytes, pids
        self.tmp_bytes, self.fsize_bytes = tmp_bytes, fsize_bytes
        self.out_bytes, self.poll_s = out_bytes, poll_s
        self.cgroup_force = cgroup_force

    def run(self, argv, workdir, cpu_s, wall_s, ro_binds=(), work_ro=False, env=None):
        """Run argv with /work bound to workdir. Kills at cpu_s CPU seconds
        (summed over all processes) or wall_s seconds."""
        if not sys.platform.startswith("linux") or os.geteuid() != 0:
            raise SandboxError("the sandbox needs Linux and root")
        if not hasattr(os, "unshare"):
            raise SandboxError("the sandbox needs Python 3.12 or later")
        workdir = os.path.realpath(workdir)
        if not os.path.isdir(workdir):
            raise SandboxError("workdir does not exist: %s" % workdir)
        for src, dst in ro_binds:
            if not os.path.exists(src) or not dst.startswith("/") or ".." in dst.split("/"):
                raise SandboxError("bad read-only bind: %r -> %r" % (src, dst))

        cg = CGroup("headroom-" + uuid.uuid4().hex[:12], self.mem_bytes, self.pids, force=self.cgroup_force)
        root = tempfile.mkdtemp(prefix="headroom-root-")
        cfg = {
            "argv": list(argv), "env": dict(DEFAULT_ENV if env is None else env),
            "root": root, "workdir": workdir, "work_ro": bool(work_ro),
            "ro_binds": [[os.path.realpath(s), d] for s, d in ro_binds],
            "uid": self.uid, "gid": self.gid,
            "tmp_bytes": self.tmp_bytes, "fsize_bytes": self.fsize_bytes,
            "procs_files": cg.procs_files,
            "rlimit_as": None if cg.mem_enforced else self.mem_bytes,
            "rlimit_nproc": None if cg.pids_enforced else self.pids,
        }
        cfg_r, cfg_w = os.pipe()
        st_r, st_w = os.pipe()
        proc = None
        cap = _Capture(self.out_bytes)
        status = b""
        killed = None
        t0 = time.monotonic()
        try:
            proc = subprocess.Popen(
                [sys.executable, "-I", _INIT, str(cfg_r), str(st_w)],
                pass_fds=[cfg_r, st_w], stdin=subprocess.DEVNULL,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                env={}, cwd="/", start_new_session=True)
            os.close(cfg_r); cfg_r = None
            os.close(st_w); st_w = None
            with os.fdopen(cfg_w, "w") as f:
                cfg_w = None
                json.dump(cfg, f)

            sel = selectors.DefaultSelector()
            sel.register(proc.stdout, selectors.EVENT_READ, "out")
            sel.register(st_r, selectors.EVENT_READ, "status")
            open_streams = 2
            while True:
                for key, _ in sel.select(self.poll_s) if open_streams else ():
                    data = os.read(key.fd, 65536)
                    if not data:
                        sel.unregister(key.fileobj)
                        open_streams -= 1
                    elif key.data == "out":
                        cap.add(data)
                    else:
                        status += data
                if not open_streams:
                    try:
                        proc.wait(self.poll_s)
                    except subprocess.TimeoutExpired:
                        pass
                if proc.poll() is not None and not open_streams:
                    break
                if killed is None:
                    if cg.usage() >= cpu_s:
                        killed = "cpu"
                    elif time.monotonic() - t0 >= wall_s:
                        killed = "wall"
                    if killed:
                        proc.kill()  # PID 1 of the sandbox dies with it, and so does the namespace
                        cg.kill()
            rc = proc.returncode
        finally:
            for fd in (cfg_r, cfg_w, st_w, st_r):
                if fd is not None:
                    try:
                        os.close(fd)
                    except OSError:
                        pass
            if proc is not None:
                if proc.poll() is None:
                    proc.kill()
                try:
                    cg.kill()
                finally:
                    proc.wait()
                    if proc.stdout:
                        proc.stdout.close()
            try:
                cpu = cg.usage()
                oom = cg.oom_killed()
            finally:
                cg.remove()
                shutil.rmtree(root, ignore_errors=True)
        if status:
            raise SandboxError(status.decode("utf-8", "replace"))
        if killed is None and oom:
            killed = "mem"
        return Result(rc=rc, output=cap.text(), cpu_s=cpu, wall_s=time.monotonic() - t0,
                      killed=killed, cpu_mode=cg.cpu_mode, mem_enforced=cg.mem_enforced,
                      pids_enforced=cg.pids_enforced)
