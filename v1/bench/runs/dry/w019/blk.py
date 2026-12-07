import numpy as np, sys, time, math
# representation: f fixed points + k orbits of size m under a cyclic shift; SA over orbit-constant signs
D = sys.path[0]
rng = np.random.default_rng(int(sys.argv[1]))
jobs = sys.argv[2:]  # each "f,k,m,T"

def build(f, k, m):
    n = f + k * m
    P = -np.ones((n, n), dtype=np.int64)
    ids = {}
    def gid(key):
        if key not in ids: ids[key] = len(ids)
        return ids[key]
    for i in range(n):
        for j in range(n):
            if i == j: continue
            if i < f and j < f: key = ('F', i, j)
            elif i < f: key = ('R', i, (j - f) // m)
            elif j < f: key = ('C', (i - f) // m, j)
            else:
                a, x = divmod(i - f, m); b, y = divmod(j - f, m)
                key = ('O', a, b, (y - x) % m)
            P[i, j] = gid(key)
    return n, P, len(ids)

def sa(f, k, m, T):
    n, P, np_ = build(f, k, m)
    masks = [np.nonzero(P.ravel() == p)[0] for p in range(np_)]
    best = -1; bestM = None
    tend = time.process_time() + T
    while time.process_time() < tend:
        s = rng.choice([-1.0, 1.0], size=np_)
        M = np.zeros((n, n)); Mf = M.ravel()
        for p in range(np_): Mf[masks[p]] = s[p]
        cur = np.linalg.slogdet(M)[1]
        steps = 6000 + 150 * np_
        t_hi, t_lo = 0.25, 0.004
        for it in range(steps):
            if (it & 255) == 0 and time.process_time() > tend: break
            temp = t_hi * (t_lo / t_hi) ** (it / steps)
            p = rng.integers(np_)
            Mf[masks[p]] *= -1
            new = np.linalg.slogdet(M)[1]
            if new >= cur or rng.random() < math.exp((new - cur) / temp):
                cur = new
                if cur > best + 1e-9:
                    best = cur; bestM = M.copy()
            else:
                Mf[masks[p]] *= -1
    return n, best, bestM, np_

for job in jobs:
    f, k, m, T = job.split(',')
    f, k, m, T = int(f), int(k), int(m), float(T)
    n, best, M, np_ = sa(f, k, m, T)
    d = abs(np.linalg.det(M))
    print('n', n, 'f,k,m', f, k, m, 'params', np_, 'best det', round(d), flush=True)
    if n == 23:
        with open(D + '/cand_blk_%d_%d_%d.txt' % (f, k, m), 'w') as fh:
            for r in M:
                fh.write(' '.join(str(int(x)) for x in r) + '\n')
