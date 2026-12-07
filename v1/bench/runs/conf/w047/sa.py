import sys, time, math, os
import numpy as np

R, K = 31, 16
D = os.path.dirname(os.path.abspath(__file__))
FIXED = []

def setup():
    tr = [(i, j, l) for i in range(K) for j in range(i + 1, K) for l in range(j + 1, K)]
    T = [[] for _ in range(K)]
    W = [[] for _ in range(K)]
    for t, (i, j, l) in enumerate(tr):
        T[i].append(t); W[i].append(9)
        T[j].append(t); W[j].append(3)
        T[l].append(t); W[l].append(1)
    T = [np.array(x, dtype=np.int64) for x in T]
    W = [np.array(x, dtype=np.int64) for x in W]
    return np.array(tr), T, W

def build(M, tr):
    base = 9 * M[:, tr[:, 0]] + 3 * M[:, tr[:, 1]] + M[:, tr[:, 2]]  # R x 560
    cnt = np.zeros(560 * 27, dtype=np.int64)
    np.add.at(cnt, (np.arange(560)[None, :] * 27 + base).ravel(), 1)
    return base.astype(np.int64), cnt

def score(M, tr):
    _, cnt = build(M, tr)
    return int(np.count_nonzero(cnt))

def save(M, path):
    with open(path, 'w') as f:
        for r in range(R):
            f.write(' '.join(str(int(x)) for x in M[r]) + '\n')

def load(path):
    return np.array([[int(x) for x in ln.split()] for ln in open(path) if ln.strip()], dtype=np.int64)

def alg_init(rng):
    # 13 points of PG(2,3) + 3 random extra nonzero vectors as columns; rows = all 27 x in F_3^3, + 4 random rows
    pts = []
    for a in range(3):
        for b in range(3):
            for c in range(3):
                v = (a, b, c)
                nz = [x for x in v if x]
                if nz and nz[0] == 1:
                    pts.append(v)
    if FIXED:
        pts += FIXED
    while len(pts) < K:
        pts.append(tuple(rng.integers(0, 3, 3)))
    M = np.zeros((R, K), dtype=np.int64)
    xs = [(a, b, c) for a in range(3) for b in range(3) for c in range(3)]
    for r, x in enumerate(xs):
        for c, p in enumerate(pts):
            M[r, c] = (x[0] * p[0] + x[1] * p[1] + x[2] * p[2]) % 3
    M[27:] = rng.integers(0, 3, (R - 27, K))
    return M

def main():
    seed = int(sys.argv[1]); tlim = float(sys.argv[2])
    T0 = float(sys.argv[3]); T1 = float(sys.argv[4])
    init = sys.argv[5]; out = sys.argv[6]
    rng = np.random.default_rng(seed)
    tr, T, W = setup()
    if init == 'rand':
        M = rng.integers(0, 3, (R, K)).astype(np.int64)
    elif init == 'alg':
        M = alg_init(rng)
    elif init == 'alg2':
        FIXED.extend([(1, 0, 0), (0, 1, 0), (0, 0, 1)])
        M = alg_init(rng)
    else:
        M = load(os.path.join(D, init))
    base, cnt = build(M, tr)
    cur = int(np.count_nonzero(cnt))
    print('init', cur, flush=True)
    best = cur; bestM = M.copy()
    off = [T[c] * 27 for c in range(K)]
    t0 = time.process_time()
    it = 0
    B = 20000
    cnz = np.count_nonzero
    lastsave = t0
    while True:
        el = time.process_time() - t0
        if el >= tlim:
            break
        frac = el / tlim
        temp = T0 * (T1 / T0) ** frac
        ex = [math.exp(-d / temp) for d in range(0, 120)]
        rr = rng.integers(0, R, B).tolist(); cc = rng.integers(0, K, B).tolist()
        dd = rng.integers(1, 3, B).tolist(); uu = rng.random(B).tolist()
        for n in range(B):
            r = rr[n]; c = cc[n]
            a = int(M[r, c]); b = (a + dd[n]) % 3
            Tc = T[c]
            sh = (b - a) * W[c]
            io = off[c] + base[r, Tc]
            inw = io + sh
            d = cnz(cnt[inw] == 0) - cnz(cnt[io] == 1)
            if d >= 0 or uu[n] < ex[-d]:
                cnt[io] -= 1; cnt[inw] += 1
                base[r, Tc] += sh
                M[r, c] = b
                cur += d
                if cur > best:
                    best = cur; bestM = M.copy()
        it += B
        now = time.process_time()
        if now - lastsave > 5:
            lastsave = now
            save(bestM, out)
            print('t=%.1f T=%.3f cur=%d best=%d it=%d' % (now - t0, temp, cur, best, it), flush=True)
    assert score(bestM, tr) == best
    save(bestM, out)
    print('FINAL', best, 'iters', it, 'colcounts', [np.bincount(bestM[:, c], minlength=3).tolist() for c in range(K)])

main()
