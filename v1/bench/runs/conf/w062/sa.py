import sys, time, math, itertools
import numpy as np
R, K = 31, 16
tag = sys.argv[1]; seed = int(sys.argv[2]); TL = float(sys.argv[3]); mode = sys.argv[4]
T0 = float(sys.argv[5]); T1 = float(sys.argv[6])
rng = np.random.default_rng(seed)
tris = list(itertools.combinations(range(K), 3))
NT = len(tris)
tri_idx = [[] for _ in range(K)]; wt = [[] for _ in range(K)]
for t, tr in enumerate(tris):
    for p, c in enumerate(tr):
        tri_idx[c].append(t); wt[c].append((9, 3, 1)[p])
tri_idx = [np.array(a) for a in tri_idx]; wt = [np.array(a) for a in wt]
TA = np.array(tris)

def load(path):
    return np.array([[int(x) for x in l.split()] for l in open(path) if l.split()])

if mode == 'rand':
    M = rng.integers(0, 3, size=(R, K))
elif mode.startswith('lin'):
    M = rng.integers(0, 3, size=(R, K))
    pts = []
    for v in itertools.product(range(3), repeat=3):
        nz = [x for x in v if x]
        if nz and nz[0] == 1: pts.append(v)
    xs = list(itertools.product(range(3), repeat=3))
    for r, x in enumerate(xs):
        for c, p in enumerate(pts[:int(mode[3:] or 13)]):
            M[r, c] = sum(a * b for a, b in zip(x, p)) % 3
else:
    M = load(mode)

code = 9 * M[:, TA[:, 0]] + 3 * M[:, TA[:, 1]] + M[:, TA[:, 2]]   # R x NT
cnt = np.zeros((NT, 27), dtype=np.int64)
for r in range(R):
    cnt[np.arange(NT), code[r]] += 1
score = int((cnt > 0).sum())
best = score; bestM = M.copy()
print('start', score, flush=True)

def save():
    with open('sol_%s.txt' % tag, 'w') as f:
        f.write('\n'.join(' '.join(map(str, row)) for row in bestM) + '\n')

t0 = time.process_time(); it = 0; lastsave = t0
B = 20000
T = T0
while True:
    el = time.process_time() - t0
    if el > TL: break
    T = T0 * (T1 / T0) ** (el / TL)
    rs = rng.integers(0, R, B).tolist(); cs = rng.integers(0, K, B).tolist()
    ds = rng.integers(1, 3, B).tolist(); us = rng.random(B).tolist()
    for k in range(B):
        r = rs[k]; c = cs[k]; old = int(M[r, c]); v = (old + ds[k]) % 3
        t = tri_idx[c]
        oc = code[r, t]
        nc = oc + (v - old) * wt[c]
        d = int(np.count_nonzero(cnt[t, nc] == 0)) - int(np.count_nonzero(cnt[t, oc] == 1))
        if d >= 0 or us[k] < math.exp(d / T):
            cnt[t, oc] -= 1; cnt[t, nc] += 1
            code[r, t] = nc; M[r, c] = v; score += d
            if score > best:
                best = score; bestM = M.copy()
    it += B
    now = time.process_time()
    if now - lastsave > 5:
        save(); lastsave = now
        print('t=%.0f T=%.3f cur=%d best=%d it=%d' % (now - t0, T, score, best, it), flush=True)
save()
print('final best', best, 'it', it)
