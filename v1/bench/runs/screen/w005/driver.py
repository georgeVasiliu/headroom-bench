import sys, os, subprocess
D = os.path.dirname(os.path.abspath(__file__))
exe = os.path.join(D, 'sa')
cmd = sys.argv[1]
if cmd == 'sa':
    if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(os.path.join(D, 'sa.c')):
        r = subprocess.run(['gcc', '-O2', '-o', exe, os.path.join(D, 'sa.c'), '-lm'], capture_output=True, text=True)
        print('compile', r.returncode, r.stderr[:2000])
        if r.returncode:
            sys.exit(1)
    a = sys.argv[2:]
    a[6] = a[6] if a[6] == '-' else os.path.join(D, a[6])
    a[7] = os.path.join(D, a[7])
    r = subprocess.run([exe] + a, capture_output=True, text=True)
    print(r.stdout[-3000:], r.stderr[-500:])
elif cmd == 'prod':
    # Z2 x M
    M = [list(map(int, l.split())) for l in open(os.path.join(D, sys.argv[2])) if l.strip()]
    n = len(M)
    L = [[0] * (2 * n) for _ in range(2 * n)]
    for i in range(2):
        for j in range(2):
            for r in range(n):
                for c in range(n):
                    L[i * n + r][j * n + c] = M[r][c] + n * (i ^ j)
    open(os.path.join(D, sys.argv[3]), 'w').write('\n'.join(' '.join(map(str, r)) for r in L) + '\n')
    print('ok')
