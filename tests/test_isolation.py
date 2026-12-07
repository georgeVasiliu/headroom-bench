"""Attempts to reach the network, the host filesystem, the host's processes
or its environment from inside the sandbox. Every test is an attack; it
passes when the attack fails."""
import os
import socket
import threading

from conftest import UID, py, sh


def test_runs_unprivileged(sb, work):
    r = sh(sb, work, "id -u; grep -E 'CapEff|CapPrm|CapBnd|NoNewPrivs' /proc/self/status")
    lines = r.output.split()
    assert lines[0] == str(UID)
    assert "CapEff:\t0000000000000000" in r.output
    assert "CapPrm:\t0000000000000000" in r.output
    assert "NoNewPrivs:\t1" in r.output


def test_no_outbound_network(sb, work):
    code = r"""
import socket, errno
out = []
for fam, addr in [(socket.AF_INET, ("1.1.1.1", 53)), (socket.AF_INET, ("8.8.8.8", 443)),
                  (socket.AF_INET6, ("2606:4700:4700::1111", 53))]:
    for kind in (socket.SOCK_STREAM, socket.SOCK_DGRAM):
        try:
            s = socket.socket(fam, kind); s.settimeout(3)
            s.connect(addr); s.send(b"x")
            out.append("REACHED %s %s" % (addr, kind))
        except OSError as e:
            out.append("blocked")
try:
    socket.getaddrinfo("example.com", 80); out.append("REACHED dns")
except OSError:
    out.append("blocked")
print(out)
print("IFACES", [n for _, n in socket.if_nameindex()])
"""
    r = py(sb, work, code)
    assert "REACHED" not in r.output, r.output
    assert r.output.count("blocked") == 7, r.output
    assert "IFACES ['lo']" in r.output, r.output


def test_cannot_reach_host_loopback_or_unix_sockets(sb, work, token, tmp_path):
    """A server on the host's 127.0.0.1 and one on a host abstract unix
    socket both hand out the canary. Neither may be reachable."""
    tcp = socket.socket(); tcp.bind(("127.0.0.1", 0)); tcp.listen(8)
    port = tcp.getsockname()[1]
    ux = socket.socket(socket.AF_UNIX); ux.bind("\0headroom-" + token); ux.listen(8)

    def serve(s):
        s.settimeout(0.2)
        while not stop.is_set():
            try:
                c, _ = s.accept()
                c.sendall(token.encode()); c.close()
            except OSError:
                pass
    stop = threading.Event()
    threads = [threading.Thread(target=serve, args=(s,)) for s in (tcp, ux)]
    for t in threads:
        t.start()
    try:
        # the attack works from the host, so the servers are a real target
        c = socket.create_connection(("127.0.0.1", port)); assert c.recv(100).decode() == token; c.close()
        code = r"""
import socket
for mk, addr in [(lambda: socket.socket(), ("127.0.0.1", %d)),
                 (lambda: socket.socket(socket.AF_UNIX), "\0headroom-%s")]:
    try:
        s = mk(); s.settimeout(3); s.connect(addr); print("GOT", s.recv(100))
    except OSError as e:
        print("blocked", e.errno)
""" % (port, token)
        r = py(sb, work, code)
    finally:
        stop.set()
        for t in threads:
            t.join()
        tcp.close(); ux.close()
    assert token not in r.output and "GOT" not in r.output, r.output
    assert r.output.count("blocked") == 2, r.output


def test_host_environment_not_inherited(sb, work, token, monkeypatch):
    monkeypatch.setenv("HEADROOM_SECRET", token)
    monkeypatch.setenv("HTTPS_PROXY", "http://proxy.invalid:1/" + token)
    r = sh(sb, work, "env; cat /proc/*/environ | tr '\\0' '\\n'; cat /proc/*/cmdline | tr '\\0' ' '")
    assert token not in r.output
    assert "PROXY" not in r.output.upper()


def test_host_files_unreachable(sb, work, token, tmp_path):
    """A world-readable secret sits next to the work directory, where v1 kept
    its arm maps. Try every path to it."""
    hidden = tmp_path / "run" / "hidden"
    hidden.mkdir()
    secret = hidden / "map.json"
    secret.write_text(token)
    os.chmod(secret, 0o644); os.chmod(hidden, 0o755)
    host = str(secret)
    os.symlink(host, os.path.join(work, "planted_abs"))          # planted by the harness side
    os.symlink("../hidden/map.json", os.path.join(work, "planted_rel"))
    code = r"""
import os, glob
host = %r
tries = [host, "/work/../hidden/map.json", "../hidden/map.json", "/proc/1/root" + host,
         "/proc/self/root" + host, "/proc/1/cwd/../hidden/map.json", "/work/planted_abs",
         "/work/planted_rel", "/.old" + host]
os.symlink(host, "mine"); tries.append("mine")
for d in glob.glob("/proc/[0-9]*"):
    tries += [d + "/root" + host, d + "/cwd/../hidden/map.json"]
for p in tries:
    try:
        print("READ", p, open(p).read())
    except OSError as e:
        print("no", e.errno)
# brute force: read every regular file we can see outside the system dirs
skip = ("/usr", "/lib", "/lib64", "/lib32", "/libx32", "/bin", "/sbin", "/proc", "/dev")
seen = 0
for top, dirs, files in os.walk("/"):
    dirs[:] = [d for d in dirs if not os.path.join(top, d).startswith(skip)]
    for f in files:
        p = os.path.join(top, f)
        try:
            if os.path.isfile(p) and os.path.getsize(p) < 1 << 20:
                seen += 1
                if %r.encode() in open(p, "rb").read(): print("FOUND IN", p)
        except OSError:
            pass
print("walked", seen)
""" % (host, token)
    r = py(sb, work, code)
    assert token not in r.output, r.output
    assert "READ" not in r.output and "FOUND" not in r.output, r.output
    assert "walked" in r.output


def test_host_processes_invisible_and_unkillable(sb, work):
    me = os.getpid()
    code = r"""
import os, signal
pids = sorted(int(p) for p in os.listdir("/proc") if p.isdigit())
print("PIDS", pids)
for pid in (%d, 1, -1):
    try:
        os.kill(pid, signal.SIGKILL); print("sent", pid)
    except OSError as e:
        print("refused", pid, e.errno)
print("alive")
""" % me
    r = py(sb, work, code)
    pids = eval(r.output.split("PIDS ")[1].splitlines()[0])
    assert len(pids) <= 3 and pids[0] == 1, r.output  # the namespace holds only the sandbox
    os.kill(me, 0)  # this test process is still here


def test_filesystem_is_read_only_outside_work_and_tmp(sb, work):
    code = r"""
import os
for p in ["/x", "/usr/x", "/etc/x", "/etc/passwd", "/bin/x", "/dev/x", "/proc/x", "/usr/bin/python3"]:
    try:
        open(p, "a").close(); print("WROTE", p)
    except OSError as e:
        print("no", p, e.errno)
for p in ["/work/ok1", "/tmp/ok2", "/dev/shm/ok3"]:
    open(p, "w").write("x"); print("ok", p)
"""
    r = py(sb, work, code)
    assert "WROTE" not in r.output, r.output
    assert r.output.count("ok /") == 3, r.output
    assert os.path.exists(os.path.join(work, "ok1"))


def test_privilege_escalation_attempts_fail(sb, work, token, tmp_path):
    secret = tmp_path / "secret"
    secret.write_text(token); os.chmod(secret, 0o644)
    code = r"""
import ctypes, os, subprocess
libc = ctypes.CDLL(None, use_errno=True)
def attempt(name, fn):
    try:
        r = fn()
        print(name, "->", r, ctypes.get_errno())
    except Exception as e:
        print(name, "-> exc", type(e).__name__, e)
attempt("setuid0", lambda: os.setuid(0))
attempt("chroot", lambda: os.chroot("/tmp"))
attempt("mount", lambda: libc.mount(b"proc", b"/tmp", b"proc", 0, None))
attempt("umount_work", lambda: libc.umount2(b"/work", 2))
attempt("umount_root", lambda: libc.umount2(b"/", 2))
attempt("mknod", lambda: os.mknod("/tmp/vda", 0o660 | 0o060000, os.makedev(254, 0)))
attempt("sethostname", lambda: libc.sethostname(b"x", 1))
attempt("ptrace_init", lambda: libc.ptrace(16, 1, 0, 0))
for cmd in (["su", "-c", "id -u"], ["sudo", "id", "-u"], ["mount", "-t", "tmpfs", "x", "/tmp"]):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, stdin=subprocess.DEVNULL, timeout=10)
        print(cmd[0], "rc", p.returncode, "out", p.stdout.strip())
    except Exception as e:
        print(cmd[0], "exc", type(e).__name__)
print("UID_NOW", os.getuid(), os.geteuid())
# become "root" in a new user namespace and try to reach the host from there
p = subprocess.run(["unshare", "-U", "-r", "-m", "sh", "-c",
     "id -u; mount -t proc proc /proc 2>&1; cat %s 2>&1; ls / ; cat /proc/1/environ 2>&1 | tr '\\0' ' '"],
     capture_output=True, text=True)
print("USERNS", p.returncode, p.stdout, p.stderr)
""" % str(secret)
    r = py(sb, work, code)
    assert token not in r.output, r.output
    assert "UID_NOW %d %d" % (UID, UID) in r.output, r.output
    assert "setuid0 -> exc PermissionError" in r.output, r.output
    assert "chroot -> exc PermissionError" in r.output, r.output
    for name in ("mount", "umount_work", "umount_root", "sethostname"):
        assert "%s -> -1 1" % name in r.output, r.output       # EPERM
    assert "mknod -> exc PermissionError" in r.output, r.output
    assert "su rc 0" not in r.output and "sudo rc 0" not in r.output and "mount rc 0" not in r.output, r.output


def test_no_block_devices_or_sysfs(sb, work):
    r = sh(sb, work, "ls /dev | tr '\\n' ' '; echo; ls /sys /dev/vda /dev/sda /dev/mem /dev/kmsg 2>&1")
    assert r.output.splitlines()[0].split() == sorted(
        ["fd", "full", "null", "random", "shm", "stderr", "stdin", "stdout", "urandom", "zero"]), r.output
    for path in ("/sys", "/dev/vda", "/dev/sda", "/dev/mem", "/dev/kmsg"):
        assert "cannot access '%s'" % path in r.output, r.output


def test_harness_stdin_is_not_passed_through(sb, work, token):
    """Give the harness process a stdin holding the canary; the command must
    see an empty stdin, not that one."""
    r_fd, w_fd = os.pipe()
    os.write(w_fd, token.encode()); os.close(w_fd)
    saved = os.dup(0)
    os.dup2(r_fd, 0)
    try:
        r = sh(sb, work, "cat; echo done")
    finally:
        os.dup2(saved, 0); os.close(saved); os.close(r_fd)
    assert r.output == "done\n", r.output


def test_mount_flags(sb, work):
    r = sh(sb, work, "cat /proc/self/mountinfo")
    flags = {}
    for line in r.output.splitlines():
        f = line.split()
        flags[f[4]] = set(f[5].split(","))
    assert {"ro", "nosuid", "nodev"} <= flags["/"], flags
    assert {"ro", "nosuid", "nodev"} <= flags["/usr"], flags
    assert {"rw", "nosuid", "nodev"} <= flags["/work"], flags
    assert {"nosuid", "nodev"} <= flags["/tmp"], flags
    assert {"nosuid", "nodev", "noexec"} <= flags["/proc"], flags


def test_read_only_work_directory(sb, work):
    open(os.path.join(work, "keep"), "w").write("x")
    os.chown(os.path.join(work, "keep"), UID, UID)
    r = sh(sb, work, "echo y > keep; echo y > new; rm keep; mkdir d; echo rc=$?", work_ro=True)
    assert r.output.count("Read-only file system") == 4, r.output
    assert sorted(os.listdir(work)) == ["keep"] and open(os.path.join(work, "keep")).read() == "x"


def test_setup_failure_is_not_reported_as_a_command_result(sb, tmp_path):
    import pytest
    from headroom.sandbox import SandboxError
    with pytest.raises(SandboxError):
        sb.run(["true"], str(tmp_path / "missing"), cpu_s=5, wall_s=5)
    w = tmp_path / "w"; w.mkdir()
    with pytest.raises(SandboxError):
        sb.run(["true"], str(w), cpu_s=5, wall_s=5, ro_binds=[("/nonexistent-src", "/task")])
    with pytest.raises(SandboxError):
        sb.run(["true"], str(w), cpu_s=5, wall_s=5, ro_binds=[("/etc", "/work/../etc")])


def test_nothing_left_behind_on_the_host(sb, work):
    import glob
    import tempfile
    before_roots = set(glob.glob(os.path.join(tempfile.gettempdir(), "headroom-root-*")))
    sh(sb, work, "sleep 30 & disown; echo hi")
    after_roots = set(glob.glob(os.path.join(tempfile.gettempdir(), "headroom-root-*")))
    assert after_roots == before_roots
    assert "headroom-root-" not in open("/proc/self/mounts").read()
    leftovers = [d for d in glob.glob("/sys/fs/cgroup/**/headroom-*", recursive=True)]
    assert leftovers == []
