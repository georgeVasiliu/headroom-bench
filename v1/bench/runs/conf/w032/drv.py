import sys, os, subprocess
d = os.path.dirname(os.path.abspath(__file__))
exe = os.path.join(d, 'ts')
if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(os.path.join(d, 'ts.c')):
    r = subprocess.run(['gcc', '-O3', '-march=native', '-o', exe, os.path.join(d, 'ts.c')], capture_output=True, text=True)
    print('gcc rc', r.returncode, r.stderr[:2000])
    if r.returncode: sys.exit(1)
# args: groups separated by ',' : seed secs mode L tmin tex pert outfile
for g in ' '.join(sys.argv[1:]).split(','):
    p = g.split()
    p[7] = os.path.join(d, p[7])
    r = subprocess.run([exe] + p, capture_output=True, text=True)
    print(g, '->', r.stdout.strip(), r.stderr.strip()[:300])
    sys.stdout.flush()
