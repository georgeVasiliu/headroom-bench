import sys, os, subprocess
d = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(d, 'snake.c'); exe = os.path.join(d, 'snake')
if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src):
    r = subprocess.run(['gcc', '-O2', '-o', exe, src], capture_output=True, text=True)
    print('gcc rc', r.returncode, r.stderr[:2000])
    if r.returncode != 0:
        sys.exit(1)
for a in sys.argv[1:]:
    dy, dz, cyc, secs, seed, tag = a.split(',')
    r = subprocess.run([exe, dy, dz, cyc, secs, seed, os.path.join(d, 'cand_%s.txt' % tag)], capture_output=True, text=True)
    print(tag, r.returncode, r.stdout.strip(), r.stderr[:500])
    sys.stdout.flush()
