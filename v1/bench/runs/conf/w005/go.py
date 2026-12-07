import subprocess, sys, os
d = os.path.dirname(os.path.abspath(__file__))
exe = os.path.join(d, "lns")
if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(os.path.join(d, "lns.c")):
    r = subprocess.run(["gcc", "-O2", "-o", exe, os.path.join(d, "lns.c"), "-lm"], capture_output=True, text=True)
    print("compile", r.returncode, r.stderr[:2000])
    if r.returncode != 0:
        sys.exit(1)
# args: secs seed T0 T1 infile outfile [maxL budget]
a = sys.argv[1:]
a[4] = os.path.join(d, a[4]); a[5] = os.path.join(d, a[5])
r = subprocess.run([exe] + a, capture_output=True, text=True)
print(r.stdout, r.stderr[:500])
