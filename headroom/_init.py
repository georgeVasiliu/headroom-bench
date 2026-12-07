"""Sandbox bootstrap. Executed as a script by sandbox.py, never imported.

Starts as root in the host namespaces, reads its configuration from an
inherited pipe, joins the accounting cgroup, then builds a private world:
new mount, PID, network, IPC, UTS (and cgroup) namespaces; a fresh root with
read-only system directories and the work directory; no privileges. The
command then runs under a PID-1 reaper; when the command exits, the PID
namespace dies and takes every stray descendant with it.

Everything is imported up front: after pivot_root the host's Python
installation may no longer be reachable.
"""
import ctypes
import json
import os
import platform
import resource
import shutil
import signal
import sys

MS_RDONLY, MS_NOSUID, MS_NODEV, MS_NOEXEC = 1, 2, 4, 8
MS_REMOUNT, MS_BIND, MS_REC, MS_PRIVATE = 32, 4096, 16384, 1 << 18
MNT_DETACH = 2
PR_SET_PDEATHSIG, PR_SET_NO_NEW_PRIVS = 1, 38
SYS_PIVOT_ROOT = {"x86_64": 155, "aarch64": 41}

libc = ctypes.CDLL(None, use_errno=True)
libc.mount.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_char_p, ctypes.c_ulong, ctypes.c_char_p]
libc.umount2.argtypes = [ctypes.c_char_p, ctypes.c_int]


def _b(s):
    return None if s is None else os.fsencode(s)


def _check(ret, what):
    if ret != 0:
        e = ctypes.get_errno()
        raise OSError(e, "%s: %s" % (what, os.strerror(e)))


def mount(src, dst, fstype=None, flags=0, data=None):
    _check(libc.mount(_b(src), _b(dst), _b(fstype), flags, _b(data)), "mount %s on %s" % (src, dst))


def bind(src, dst, readonly):
    mount(src, dst, None, MS_BIND | MS_REC)
    flags = MS_REMOUNT | MS_BIND | MS_NOSUID | MS_NODEV | (MS_RDONLY if readonly else 0)
    mount(None, dst, None, flags)


def build_root(cfg):
    root = cfg["root"]
    mount(None, "/", None, MS_REC | MS_PRIVATE)
    mount("tmpfs", root, "tmpfs", MS_NOSUID | MS_NODEV, "size=16m,mode=755")

    for d in ("/usr", "/bin", "/sbin", "/lib", "/lib64", "/lib32", "/libx32"):
        if os.path.islink(d):
            os.symlink(os.readlink(d), root + d)
        elif os.path.isdir(d):
            os.mkdir(root + d)
            bind(d, root + d, readonly=True)

    os.mkdir(root + "/etc")
    with open(root + "/etc/passwd", "w") as f:
        f.write("root:x:0:0:root:/:/bin/sh\nsolver:x:%d:%d:solver:/work:/bin/sh\n" % (cfg["uid"], cfg["gid"]))
    with open(root + "/etc/group", "w") as f:
        f.write("root:x:0:\nsolver:x:%d:\n" % cfg["gid"])
    for name in ("ld.so.cache", "ld.so.conf", "localtime"):
        if os.path.isfile("/etc/" + name):
            shutil.copyfile("/etc/" + name, root + "/etc/" + name)
    for name in ("alternatives", "ld.so.conf.d"):
        if os.path.isdir("/etc/" + name):
            os.mkdir(root + "/etc/" + name)
            bind("/etc/" + name, root + "/etc/" + name, readonly=True)

    os.mkdir(root + "/proc")
    mount("proc", root + "/proc", "proc", MS_NOSUID | MS_NODEV | MS_NOEXEC)

    os.mkdir(root + "/dev")
    mount("tmpfs", root + "/dev", "tmpfs", MS_NOSUID, "size=64k,mode=755")
    for name in ("null", "zero", "full", "random", "urandom"):
        open(root + "/dev/" + name, "w").close()
        mount("/dev/" + name, root + "/dev/" + name, None, MS_BIND)
    os.symlink("/proc/self/fd", root + "/dev/fd")
    for i, name in enumerate(("stdin", "stdout", "stderr")):
        os.symlink("/proc/self/fd/%d" % i, root + "/dev/" + name)
    os.mkdir(root + "/dev/shm")
    mount("tmpfs", root + "/dev/shm", "tmpfs", MS_NOSUID | MS_NODEV, "size=%d,mode=1777" % cfg["tmp_bytes"])

    os.mkdir(root + "/tmp")
    mount("tmpfs", root + "/tmp", "tmpfs", MS_NOSUID | MS_NODEV, "size=%d,mode=1777" % cfg["tmp_bytes"])

    os.mkdir(root + "/work")
    bind(cfg["workdir"], root + "/work", readonly=cfg["work_ro"])

    for src, dst in cfg["ro_binds"]:
        target = root + dst
        if os.path.isdir(src):
            os.makedirs(target)
        else:
            os.makedirs(os.path.dirname(target), exist_ok=True)
            open(target, "w").close()
        bind(src, target, readonly=True)

    nr = SYS_PIVOT_ROOT.get(platform.machine())
    if nr is None:
        raise OSError("pivot_root: unsupported architecture %s" % platform.machine())
    os.mkdir(root + "/.old")
    _check(libc.syscall(nr, _b(root), _b(root + "/.old")), "pivot_root")
    os.chdir("/")
    _check(libc.umount2(b"/.old", MNT_DETACH), "umount old root")
    os.rmdir("/.old")
    mount(None, "/", None, MS_REMOUNT | MS_RDONLY | MS_NOSUID | MS_NODEV)


def drop_privileges(cfg):
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    resource.setrlimit(resource.RLIMIT_NOFILE, (1024, 1024))
    resource.setrlimit(resource.RLIMIT_FSIZE, (cfg["fsize_bytes"], cfg["fsize_bytes"]))
    if cfg.get("rlimit_as"):
        resource.setrlimit(resource.RLIMIT_AS, (cfg["rlimit_as"], cfg["rlimit_as"]))
    if cfg.get("rlimit_nproc"):
        resource.setrlimit(resource.RLIMIT_NPROC, (cfg["rlimit_nproc"], cfg["rlimit_nproc"]))
    os.setgroups([])
    os.setresgid(cfg["gid"], cfg["gid"], cfg["gid"])
    os.setresuid(cfg["uid"], cfg["uid"], cfg["uid"])
    _check(libc.prctl(PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0), "no_new_privs")
    # The kernel clears the parent-death signal on a uid change: set it again.
    _check(libc.prctl(PR_SET_PDEATHSIG, signal.SIGKILL, 0, 0, 0), "pdeathsig")
    if os.getuid() == 0 or os.geteuid() == 0:
        raise OSError("still root after dropping privileges")


def pid1(cfg, status_fd):
    """Runs as PID 1 of the new PID namespace."""
    try:
        _check(libc.prctl(PR_SET_PDEATHSIG, signal.SIGKILL, 0, 0, 0), "pdeathsig")
        libc.sethostname(b"sandbox", 7)
        build_root(cfg)
        drop_privileges(cfg)
        os.chdir("/work")
    except BaseException as e:  # report to the harness, never to the solver
        os.write(status_fd, ("setup failed: %r" % (e,)).encode())
        os._exit(125)

    main = os.fork()
    if main == 0:
        try:
            for sig in (signal.SIGPIPE, signal.SIGXFSZ, signal.SIGINT):
                signal.signal(sig, signal.SIG_DFL)
            os.execvpe(cfg["argv"][0], cfg["argv"], cfg["env"])
        except BaseException as e:
            os.write(2, ("exec failed: %s\n" % e).encode())
        os._exit(127)
    os.close(status_fd)  # the exec'd command dropped its copy (close-on-exec)
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    code = 1
    while True:
        try:
            pid, status = os.wait()
        except ChildProcessError:
            break
        except InterruptedError:
            continue
        if pid == main:
            code = os.waitstatus_to_exitcode(status)
            if code < 0:
                code = 128 - code
            break
    os._exit(code)  # the kernel now kills whatever is left in the namespace


def main():
    cfg_fd, status_fd = int(sys.argv[1]), int(sys.argv[2])
    try:
        with os.fdopen(cfg_fd) as f:
            cfg = json.load(f)
        os.set_inheritable(status_fd, False)
        for pf in cfg["procs_files"]:
            with open(pf, "w") as f:
                f.write(str(os.getpid()))
        flags = os.CLONE_NEWNS | os.CLONE_NEWPID | os.CLONE_NEWNET | os.CLONE_NEWIPC | os.CLONE_NEWUTS
        flags |= getattr(os, "CLONE_NEWCGROUP", 0)
        os.unshare(flags)
        child = os.fork()
    except BaseException as e:
        os.write(status_fd, ("setup failed: %r" % (e,)).encode())
        os._exit(125)
    if child == 0:
        pid1(cfg, status_fd)
        os._exit(125)
    os.close(status_fd)
    _, status = os.waitpid(child, 0)
    code = os.waitstatus_to_exitcode(status)
    os._exit(128 - code if code < 0 else code)


main()
