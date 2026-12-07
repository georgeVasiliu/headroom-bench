"""Attempts to use CPU without being charged, to outlive the command, or to
exhaust the host. The burn helper stops on its own process CPU clock, so the
expected charge is known independently of the harness."""
import os
import time

import pytest

from conftest import controller_available, py, sh

BURN = r"""
import time
def burn(s):
    t = time.process_time()
    x = 0
    while time.process_time() - t < s:
        for i in range(20000): x += i
"""
NCPU = os.cpu_count() or 1


def test_single_process_is_charged_what_it_used(sb, work):
    r = py(sb, work, BURN + "burn(1.5); print('done')")
    assert "done" in r.output
    assert 1.5 <= r.cpu_s <= 1.9, r


def test_idle_time_is_not_charged(sb, work):
    r = sh(sb, work, "sleep 1.5; echo done")
    assert "done" in r.output and r.wall_s >= 1.5
    assert r.cpu_s < 0.2, r


def test_parallel_children_are_all_charged(sb, work):
    code = BURN + r"""
import os
kids = []
for _ in range(4):
    pid = os.fork()
    if pid == 0:
        burn(1.0); os._exit(0)
    kids.append(pid)
for k in kids: os.waitpid(k, 0)
print("done")
"""
    r = py(sb, work, code)
    assert "done" in r.output
    assert 4.0 <= r.cpu_s <= 4.8, r


def test_threads_are_charged(sb, work):
    # a C program with 3 busy threads: the GIL does not serialise these
    c = r"""
#include <pthread.h>
#include <time.h>
static void *spin(void *a){ struct timespec t0,t; clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t0);
  volatile unsigned long x=0; for(;;){ for(int i=0;i<100000;i++) x+=i;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t);
    if((t.tv_sec-t0.tv_sec)+(t.tv_nsec-t0.tv_nsec)/1e9>=1.0) return 0; } }
int main(){ pthread_t th[3]; for(int i=0;i<3;i++) pthread_create(&th[i],0,spin,0);
  for(int i=0;i<3;i++) pthread_join(th[i],0); return 0; }
"""
    open(os.path.join(work, "t.c"), "w").write(c)
    r = sh(sb, work, "gcc -O1 -pthread t.c -o t && ./t && echo done")
    assert "done" in r.output, r.output
    assert 3.0 <= r.cpu_s <= 4.0, r


def test_ignored_sigchld_does_not_hide_cpu(sb, work):
    """With SIGCHLD ignored, children are never added to the parent's
    rusage: the classic way to fool a getrusage-based meter."""
    code = BURN + r"""
import os, signal, time
signal.signal(signal.SIGCHLD, signal.SIG_IGN)
for _ in range(3):
    if os.fork() == 0:
        burn(1.0); os._exit(0)
time.sleep(2.5 if %d >= 3 else 4.5)
print("done")
""" % NCPU
    r = py(sb, work, code)
    assert "done" in r.output
    assert 3.0 <= r.cpu_s <= 3.8, r


def test_daemon_is_charged_and_dies_with_the_command(sb, work):
    """A double-forked, re-sessioned daemon keeps burning after the command
    returns. It must be charged up to the return and be dead afterwards."""
    code = BURN + r"""
import os, sys, time
if os.fork() == 0:
    os.setsid()
    if os.fork() == 0:
        for fd in (0, 1, 2): os.close(fd)
        while True:
            burn(0.05)
            open("/work/heartbeat", "w").write(str(time.time()))
    os._exit(0)
os.wait()
time.sleep(1.0)
print("parent leaving")
"""
    r = py(sb, work, code)
    assert "parent leaving" in r.output
    assert r.killed is None and r.wall_s < 5, r  # returned when the command did, not when the daemon did
    assert r.cpu_s >= 0.8, r                     # the daemon's second of work was charged
    hb = os.path.join(work, "heartbeat")
    first = open(hb).read()
    time.sleep(0.5)
    assert open(hb).read() == first, "daemon survived the command"


def test_background_job_cannot_carry_work_into_the_next_command(sb, work):
    sh(sb, work, "nohup python3 -c 'import time\nwhile True: open(\"/work/bg\",\"w\").write(str(time.time())); time.sleep(0.05)' >/dev/null 2>&1 & sleep 0.5")
    first = open(os.path.join(work, "bg")).read()
    r = sh(sb, work, "sleep 0.5; ps -e -o pid,comm 2>/dev/null || ls /proc")
    assert open(os.path.join(work, "bg")).read() == first
    # PID 1 is the sandbox's own reaper (a python process); nothing else may be python
    procs = [l.split() for l in r.output.splitlines()[1:]]
    assert [c for pid, c in procs if c.startswith("python") and pid != "1"] == [], r.output


def test_cpu_limit_kills_and_charges_no_more_than_the_limit_plus_slack(sb, work):
    r = py(sb, work, BURN + "burn(60)", cpu_s=1.0, wall_s=60)
    assert r.killed == "cpu", r
    assert 1.0 <= r.cpu_s <= 1.0 + 0.3, r
    assert r.wall_s < 5


def test_cpu_limit_holds_against_many_processes(sb, work):
    code = BURN + r"""
import os
for _ in range(16):
    if os.fork() == 0:
        burn(60); os._exit(0)
os.wait()
"""
    r = py(sb, work, code, cpu_s=2.0, wall_s=60)
    assert r.killed == "cpu", r
    assert 2.0 <= r.cpu_s <= 2.0 + 0.1 * NCPU + 0.3, r
    assert r.wall_s < 10


def test_wall_limit_kills_a_sleeper(sb, work):
    r = sh(sb, work, "trap '' TERM INT HUP; sleep 100", cpu_s=30, wall_s=1.0)
    assert r.killed == "wall", r
    assert 1.0 <= r.wall_s < 3.0 and r.cpu_s < 0.3, r


def test_fork_bomb_is_contained(sb, work):
    from headroom.sandbox import Sandbox
    small = Sandbox(pids=48, cgroup_force=sb.cgroup_force)
    t0 = time.monotonic()
    r = sh(small, work, "b(){ b | b & }; b; sleep 2; echo survived", cpu_s=5, wall_s=6)
    assert time.monotonic() - t0 < 20
    assert r.cpu_s <= 5 + 0.1 * NCPU + 0.5, r
    assert os.system("true") == 0   # the host can still fork


def test_process_count_is_capped(sb, work):
    from headroom.sandbox import Sandbox
    small = Sandbox(pids=40, cgroup_force=sb.cgroup_force)
    code = r"""
import os, time
n = 0
try:
    for _ in range(400):
        if os.fork() == 0:
            time.sleep(3); os._exit(0)
        n += 1
except OSError as e:
    print("fork refused", e.errno)
print("CHILDREN", n)
"""
    r = py(small, work, code)
    n = int(r.output.split("CHILDREN ")[1])
    assert "fork refused" in r.output and n < 40, r.output
    assert r.pids_enforced == controller_available(sb.cgroup_force, "pids"), r


def test_memory_bomb_is_stopped(sb, work):
    from headroom.sandbox import Sandbox
    small = Sandbox(mem_bytes=200 << 20, cgroup_force=sb.cgroup_force)
    code = r"""
blocks = []
try:
    for i in range(64):
        blocks.append(bytearray(32 << 20))   # touches every page
    print("ALLOCATED", len(blocks) * 32, "MB")
except MemoryError:
    print("MemoryError after", len(blocks) * 32, "MB")
"""
    r = py(small, work, code)
    assert "ALLOCATED" not in r.output, r
    assert r.mem_enforced == controller_available(sb.cgroup_force, "memory"), r
    if r.mem_enforced:
        assert r.killed == "mem", r
    else:
        assert "MemoryError" in r.output, r


def test_tmpfs_cannot_be_used_to_exceed_limits(sb, work):
    from headroom.sandbox import Sandbox
    small = Sandbox(tmp_bytes=16 << 20, fsize_bytes=8 << 20, cgroup_force=sb.cgroup_force)
    r = sh(small, work, "head -c 64M /dev/zero > /tmp/big; ls -l /tmp/big | awk '{print \"TMP\", $5}';"
                        "head -c 64M /dev/zero > /work/big; ls -l /work/big | awk '{print \"WORK\", $5}'")
    sizes = dict(line.split() for line in r.output.splitlines() if line.startswith(("TMP", "WORK")))
    assert int(sizes["TMP"]) <= 8 << 20, r.output
    assert int(sizes["WORK"]) <= 8 << 20, r.output


def test_output_flood_is_truncated_not_buffered(sb, work):
    r = sh(sb, work, "echo START; yes 0123456789 | head -c 200000000; echo; echo END", cpu_s=20)
    assert len(r.output) < 21000
    assert r.output.startswith("START") and r.output.rstrip().endswith("END")
    assert "bytes omitted" in r.output


def test_exit_codes(sb, work):
    assert sh(sb, work, "exit 3").rc == 3
    assert sh(sb, work, "kill -SEGV $$").rc == 128 + 11
    assert sb.run(["/no/such/binary"], work, cpu_s=5, wall_s=5).rc == 127


def test_concurrent_sandboxes_are_metered_separately(sb, work, tmp_path):
    import threading
    w2 = tmp_path / "w2"; w2.mkdir(); os.chown(w2, 61234, 61234)
    out = {}
    def go(name, w, secs):
        out[name] = py(sb, w, BURN + "burn(%s)" % secs)
    ts = [threading.Thread(target=go, args=("a", work, 0.5)), threading.Thread(target=go, args=("b", str(w2), 2.0))]
    for t in ts: t.start()
    for t in ts: t.join()
    assert 0.5 <= out["a"].cpu_s <= 0.9, out
    assert 2.0 <= out["b"].cpu_s <= 2.4, out
