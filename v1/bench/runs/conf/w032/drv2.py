import sys, os, subprocess
d = os.path.dirname(os.path.abspath(__file__))
def build(src, exe, extra=()):
    exe = os.path.join(d, exe); src = os.path.join(d, src)
    if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src):
        r = subprocess.run(['gcc', '-O3', '-march=native', *extra, '-o', exe, src], capture_output=True, text=True)
        print('gcc', exe, r.returncode, r.stderr[:1500])
        if r.returncode: sys.exit(1)
build('ts.c', 'ts'); build('sk.c', 'sk179'); build('sk.c', 'sk177', ['-DM=177'])
# groups separated by ',': prog args... ; any arg ending in .txt is made absolute
for g in ' '.join(sys.argv[1:]).split(','):
    p = g.split()
    p = [os.path.join(d, x) if x.endswith('.txt') else x for x in p]
    p[0] = os.path.join(d, p[0])
    r = subprocess.run(p, capture_output=True, text=True)
    print(g, '-> rc', r.returncode, r.stdout.strip(), r.stderr.strip()[:300])
    sys.stdout.flush()
