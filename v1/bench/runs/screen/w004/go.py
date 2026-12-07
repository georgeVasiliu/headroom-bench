import subprocess, sys, os
here = os.path.dirname(os.path.abspath(__file__))
exe = os.path.join(here, 'sa')
if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(os.path.join(here, 'sa.c')):
    r = subprocess.run(['gcc', '-O2', '-march=native', '-o', exe, os.path.join(here, 'sa.c'), '-lm'], capture_output=True, text=True)
    print('gcc rc', r.returncode, r.stderr[:2000])
    if r.returncode != 0:
        sys.exit(1)
args = sys.argv[1:]
r = subprocess.run([exe] + args + [os.path.join(here, 'solution.txt')], capture_output=True, text=True)
print(r.stdout[-6000:])
print(r.stderr[-2000:])
