import os, subprocess, sys, shutil
D = os.path.dirname(os.path.abspath(__file__))
exe = os.path.join(D, 'snake'); src = os.path.join(D, 'snake.c')
if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src):
    r = subprocess.run(['gcc', '-O2', '-o', exe, src, '-lm'], capture_output=True, text=True)
    print('compile', r.returncode, r.stderr[:2000])
    if r.returncode: sys.exit(1)
# args: seed secs T0 infile outfile kmax budget finalfile lam T1
a = [exe] + sys.argv[1:]
for i in (4, 5, 8): a[i] = os.path.join(D, a[i])
r = subprocess.run(a, capture_output=True, text=True)
print(r.returncode, r.stdout, r.stderr[:500])
def n(p):
    try: return sum(1 for l in open(p) if l.strip())
    except Exception: return 0
o = a[5]; s = os.path.join(D, 'solution.txt')
print('out', n(o), 'sol', n(s))
if n(o) > n(s):
    shutil.copy(o, s); print('solution updated')
