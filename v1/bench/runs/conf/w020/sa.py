import sys, time, os, math, itertools
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
mode = sys.argv[1]; secs = float(sys.argv[2]); seed = int(sys.argv[3])
T0 = float(sys.argv[4]); T1 = float(sys.argv[5])
rng = np.random.default_rng(seed)
R, K = 31, 16
trip = list(itertools.combinations(range(K), 3))
NT = len(trip)
tarr = np.array(trip)

def score(M):
    code = 9 * M[:, tarr[:, 0]] + 3 * M[:, tarr[:, 1]] + M[:, tarr[:, 2]]
    cnt = np.zeros(NT * 27, dtype=np.int64)
    np.add.at(cnt, (np.arange(NT)[None, :] * 27 + code).ravel(), 1)
    return int((cnt > 0).sum()), code, cnt

def load(p):
    return np.array([[int(x) for x in l.split()] for l in open(p) if l.split()], dtype=np.int64)

def save(M, p):
    with open(p, 'w') as f:
        for r in M:
            f.write(' '.join(str(int(x)) for x in r) + '\n')

if mode == 'lin':
    pts = []
    for v in itertools.product(range(3), repeat=3):
        if any(v) and v[[i for i in range(3) if v[i]][0]] == 1:
            pts.append(v)
    M = rng.integers(0, 3, size=(R, K))
    xs = list(itertools.product(range(3), repeat=3))
    for c, p in enumerate(pts):
        for r, x in enumerate(xs):
            M[r, c] = (p[0] * x[0] + p[1] * x[1] + p[2] * x[2]) % 3
elif mode == 'rand':
    M = rng.integers(0, 3, size=(R, K))
else:
    M = load(os.path.join(D, mode))
M = M.astype(np.int64)
cur, code, cnt = score(M)
print('init', cur)
best = cur; bestM = M.copy()
solp = os.path.join(D, 'solution.txt')
solscore = score(load(solp))[0]

Tc = []; Mu = []; T27 = []
for c in range(K):
    ids = [t for t in range(NT) if c in trip[t]]
    Tc.append(np.array(ids))
    Mu.append(np.array([[9, 3, 1][trip[t].index(c)] for t in ids]))
    T27.append(np.array(ids) * 27)

t0 = time.process_time(); it = 0; T = T0
B = 20000
while True:
    el = time.process_time() - t0
    if el > secs: break
    T = T0 * (T1 / T0) ** (el / secs)
    rr = rng.integers(0, R, B); cc = rng.integers(0, K, B); dd = rng.integers(1, 3, B); uu = rng.random(B)
    for k in range(B):
        r = rr[k]; c = cc[k]
        a = M[r, c]; b = (a + dd[k]) % 3
        tc = Tc[c]
        old = code[r, tc]
        new = old + (b - a) * Mu[c]
        io = T27[c] + old; ino = T27[c] + new
        d = int(np.count_nonzero(cnt[ino] == 0)) - int(np.count_nonzero(cnt[io] == 1))
        if d >= 0 or uu[k] < math.exp(d / T):
            cnt[io] -= 1; cnt[ino] += 1
            code[r, tc] = new; M[r, c] = b; cur += d
            if cur > best:
                best = cur; bestM = M.copy()
    it += B
    if best > solscore:
        solscore = best; save(bestM, solp)
assert score(bestM)[0] == best
if best >= solscore:
    save(bestM, solp)
print('iters', it, 'final cur', cur, 'best', best, 'T', T)
