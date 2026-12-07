"""CPU accounting and resource limits through cgroups (v1 or v2).

The cgroup is the only CPU meter the harness trusts: it counts every thread of
every descendant, whatever the process tree does (double forks, ignored
SIGCHLD, new sessions). If no cgroup CPU meter is available we refuse to run.
"""
import os
import signal
import time


class CGroupError(RuntimeError):
    pass


def _hierarchies():
    """Return ({controller: mountpoint} for v1, mountpoint-or-None for v2)."""
    v1, v2 = {}, None
    with open("/proc/self/mounts") as f:
        for line in f:
            parts = line.split()
            if len(parts) < 4:
                continue
            mnt, fstype, opts = parts[1], parts[2], parts[3].split(",")
            if fstype == "cgroup":
                for name in ("cpuacct", "memory", "pids"):
                    if name in opts:
                        v1.setdefault(name, mnt)
            elif fstype == "cgroup2" and v2 is None:
                v2 = mnt
    return v1, v2


def _write(path, value):
    with open(path, "w") as f:
        f.write(str(value))


def _read(path):
    with open(path) as f:
        return f.read()


class CGroup:
    """One sandbox invocation's group. Create, hand `procs_files` to the child
    so it can join, poll `usage()`, then `kill()` and `remove()`."""

    def __init__(self, name, mem_bytes=None, pids=None, force=None):
        v1, v2 = _hierarchies()
        if force == "v1":
            v2 = None
        elif force == "v2":
            v1 = {}
        self.name = name
        self._dirs = []  # every directory we created, each joined by the child
        self._v2dir = None
        self.mem_enforced = False
        self.pids_enforced = False
        self._mem = None
        try:
            if "cpuacct" in v1:
                d = self._mk(os.path.join(v1["cpuacct"], name))
                self._cpu = ("v1", d)
            elif v2:
                d = self._mk2(v2)
                if not os.path.exists(os.path.join(d, "cpu.stat")):
                    raise CGroupError("cgroup v2 without cpu.stat")
                self._cpu = ("v2", d)
            else:
                raise CGroupError("no cgroup CPU accounting available (need cpuacct v1 or cgroup v2)")
            self.cpu_mode = "cgroup" + self._cpu[0]

            if mem_bytes:
                if "memory" in v1:
                    d = self._mk(os.path.join(v1["memory"], name))
                    _write(os.path.join(d, "memory.limit_in_bytes"), mem_bytes)
                    sw = os.path.join(d, "memory.memsw.limit_in_bytes")
                    if os.path.exists(sw):
                        _write(sw, mem_bytes)
                    self._mem = ("v1", d)
                    self.mem_enforced = True
                elif v2:
                    d = self._mk2(v2)
                    if os.path.exists(os.path.join(d, "memory.max")):
                        _write(os.path.join(d, "memory.max"), mem_bytes)
                        sw = os.path.join(d, "memory.swap.max")
                        if os.path.exists(sw):
                            _write(sw, 0)
                        self._mem = ("v2", d)
                        self.mem_enforced = True
            if pids:
                if "pids" in v1:
                    d = self._mk(os.path.join(v1["pids"], name))
                    _write(os.path.join(d, "pids.max"), pids)
                    self.pids_enforced = True
                elif v2:
                    d = self._mk2(v2)
                    if os.path.exists(os.path.join(d, "pids.max")):
                        _write(os.path.join(d, "pids.max"), pids)
                        self.pids_enforced = True
        except BaseException:
            self.remove()
            raise

    def _mk(self, d):
        os.mkdir(d)
        self._dirs.append(d)
        return d

    def _mk2(self, v2root):
        if self._v2dir is None:
            self._v2dir = self._mk(os.path.join(v2root, self.name))
        return self._v2dir

    @property
    def procs_files(self):
        return [os.path.join(d, "cgroup.procs") for d in self._dirs]

    def usage(self):
        """CPU seconds (user + system) consumed by the group so far."""
        kind, d = self._cpu
        if kind == "v1":
            return int(_read(os.path.join(d, "cpuacct.usage"))) / 1e9
        for line in _read(os.path.join(d, "cpu.stat")).splitlines():
            if line.startswith("usage_usec"):
                return int(line.split()[1]) / 1e6
        raise CGroupError("usage_usec missing from cpu.stat")

    def pids(self):
        out = set()
        for pf in self.procs_files:
            try:
                out.update(int(x) for x in _read(pf).split())
            except OSError:
                pass
        return out

    def kill(self, timeout=10.0):
        """SIGKILL everything in the group and wait until it is empty."""
        deadline = time.monotonic() + timeout
        while True:
            for d in self._dirs:
                k = os.path.join(d, "cgroup.kill")
                if os.path.exists(k):
                    try:
                        _write(k, 1)
                    except OSError:
                        pass
            left = self.pids()
            for pid in left:
                try:
                    os.kill(pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            if not left:
                return
            if time.monotonic() > deadline:
                raise CGroupError("cgroup %s still has processes: %s" % (self.name, sorted(left)))
            time.sleep(0.005)

    def oom_killed(self):
        if not self._mem:
            return False
        kind, d = self._mem
        try:
            if kind == "v1":
                for line in _read(os.path.join(d, "memory.oom_control")).splitlines():
                    if line.startswith("oom_kill ") and int(line.split()[1]) > 0:
                        return True
                return False
            for line in _read(os.path.join(d, "memory.events")).splitlines():
                if line.startswith("oom_kill ") and int(line.split()[1]) > 0:
                    return True
        except OSError:
            pass
        return False

    def remove(self):
        for d in reversed(self._dirs):
            for _ in range(200):
                try:
                    os.rmdir(d)
                    break
                except FileNotFoundError:
                    break
                except OSError:
                    time.sleep(0.01)
        self._dirs = []
