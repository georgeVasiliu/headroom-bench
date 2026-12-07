import sys, os, subprocess
d = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(d, 'orb.c'); exe = os.path.join(d, 'orb')
if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src):
    r = subprocess.run(['gcc', '-O2', '-o', exe, src], capture_output=True, text=True)
    print('gcc rc', r.returncode, r.stderr[:2000])
    if r.returncode != 0:
        sys.exit(1)
# each arg: sx,ax,sy,ay,sz,az,cyc,secs,seed,tag[,altp[,seedfile]]
for a in sys.argv[1:]:
    f = a.split(',')
    args = f[:9] + [os.path.join(d, 'cand_%s.txt' % f[9])] + f[10:11] + [os.path.join(d, x) for x in f[11:12]]
    r = subprocess.run([exe] + args, capture_output=True, text=True)
    print(f[9], r.returncode, r.stdout.strip(), r.stderr[:500])
    sys.stdout.flush()
