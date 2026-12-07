import subprocess, sys, os
d = os.path.dirname(os.path.abspath(__file__))
exe = os.path.join(d, 'sa')
if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(os.path.join(d, 'sa.c')):
    r = subprocess.run(['gcc', '-O2', '-o', exe, os.path.join(d, 'sa.c'), '-lm'], capture_output=True, text=True)
    print('gcc', r.returncode, r.stderr[:2000])
    if r.returncode: sys.exit(1)
# args: secs seed T0 T1 warm
a = sys.argv[1:]
r = subprocess.run([exe] + a + [os.path.join(d, 'solution.txt')], capture_output=True, text=True)
print(r.stdout, r.stderr[:1000])
