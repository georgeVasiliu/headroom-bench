#!/usr/bin/env python3
"""Compute-limited runner. usage: python3 run.py <workdir> <script.py> [args...]
Tracks cumulative CPU seconds per workdir in <workdir>/.cpu_ledger.json. Budget is fixed.
One run at a time per workdir. A run that is stopped from outside is still charged."""
import sys, os, json, resource, subprocess, time, math, signal, fcntl, ctypes
BUDGET = 240.0
def main():
    if len(sys.argv) < 3:
        print("usage: run.py <workdir> <script.py> [args...]"); sys.exit(2)
    wd = os.path.abspath(sys.argv[1]); script = sys.argv[2]; args = sys.argv[3:]
    led_path = os.path.join(wd, ".cpu_ledger.json")
    lock = open(os.path.join(wd, ".cpu_lock"), "w")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        print("[REFUSED: another budgeted run is still in progress in this workdir. Wait for it to finish.]"); sys.exit(4)
    led = {"used": 0.0, "runs": []}
    if os.path.exists(led_path):
        led = json.load(open(led_path))
    pend = led.pop("pending", None)
    if pend:  # previous runner was hard-killed: charge its elapsed wall time, capped at its limit
        c = min(pend["lim"], time.time() - pend["t0"])
        led["used"] += c
        led["runs"].append({"script": pend["script"], "cpu": round(c, 2), "rc": "runner-killed", "t": time.time()})
        print(f"[previous run was killed from outside; charged {c:.1f} s]")
    remaining = BUDGET - led["used"]
    if remaining <= 1.0:
        json.dump(led, open(led_path, "w"))
        print(f"[BUDGET EXHAUSTED: used {led['used']:.1f} of {BUDGET:.0f} CPU s. No more compute.]"); sys.exit(3)
    lim = int(math.ceil(remaining))
    t0 = time.time()
    led["pending"] = {"script": script, "lim": lim, "t0": t0}
    json.dump(led, open(led_path, "w")); del led["pending"]
    def pre():
        os.setsid()
        resource.setrlimit(resource.RLIMIT_CPU, (lim, lim))
        resource.setrlimit(resource.RLIMIT_AS, (2 << 30, 2 << 30))
        try: ctypes.CDLL("libc.so.6").prctl(1, signal.SIGKILL)  # die with the runner
        except Exception: pass
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
    p = subprocess.Popen([sys.executable, script] + args, cwd=wd, preexec_fn=pre, env=env)
    stopped = []; seen_box = []
    def onsig(s, f):
        stopped.append(s)
        try: seen_box.append(sample())
        except Exception: pass
        try: os.killpg(p.pid, signal.SIGKILL)
        except Exception: pass
    for s in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP):
        signal.signal(s, onsig)
    rc = None
    tick = os.sysconf('SC_CLK_TCK'); seen = 0.0
    def sample():  # CPU of every live process in the child's session, incl. reaped descendants
        tot = 0.0
        for d in os.listdir('/proc'):
            if not d.isdigit(): continue
            try:
                f = open('/proc/%s/stat' % d).read().rsplit(')', 1)[1].split()
                if int(f[3]) == p.pid: tot += sum(int(x) for x in f[11:15]) / tick
            except Exception: pass
        return tot
    deadline = time.time() + remaining * 12 + 120
    while True:
        try:
            rc = p.wait(timeout=1.0); break
        except subprocess.TimeoutExpired:
            seen = max(seen, sample())
            if stopped: p.wait(); rc = p.returncode; break
            if seen > lim + 5 or time.time() > deadline:
                try: os.killpg(p.pid, signal.SIGKILL)
                except Exception: pass
                p.wait(); rc = -999 if time.time() > deadline else -24; break
    r1 = resource.getrusage(resource.RUSAGE_CHILDREN)
    cpu = (r1.ru_utime - r0.ru_utime) + (r1.ru_stime - r0.ru_stime)
    cpu = max([cpu, seen] + seen_box)
    if rc == -999: cpu = max(cpu, remaining)
    led["used"] += cpu
    led["runs"].append({"script": script, "args": args, "cpu": round(cpu, 2), "rc": rc, "stopped": bool(stopped), "wall": round(time.time() - t0, 1), "t": time.time()})
    json.dump(led, open(led_path, "w"))
    note = " (stopped from outside)" if stopped else (" (killed: CPU limit reached)" if rc in (-9, -24, 137, 152) else (" (killed: wall timeout)" if rc == -999 else ""))
    print(f"[cpu this run: {cpu:.1f} s{note}; used {led['used']:.1f} of {BUDGET:.0f}; remaining {max(0, BUDGET - led['used']):.1f} s]", flush=True)
main()
