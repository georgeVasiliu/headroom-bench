import subprocess, sys, os
here = os.path.dirname(os.path.abspath(__file__))
name = sys.argv[1]
exe = os.path.join(here, name)
src = exe + '.c'
if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src):
    r = subprocess.run(['gcc', '-O2', '-march=native', '-o', exe, src, '-lm'], capture_output=True, text=True)
    print('gcc rc', r.returncode, r.stderr[:2000])
    if r.returncode != 0:
        sys.exit(1)
args = sys.argv[2:]
r = subprocess.run([exe] + args + [os.path.join(here, 'solution.txt')], capture_output=True, text=True)
print(r.stdout[-5000:])
print(r.stderr[-2000:])
