import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify import exact_det
N = 23
D = os.path.dirname(os.path.abspath(__file__))

def load(p):
    return np.array([[int(x) for x in l.split()] for l in open(p) if l.strip()], dtype=float)
def save(M, p):
    with open(p, "w") as f:
        for r in M:
            f.write(" ".join(str(int(x)) for x in r) + "\n")
def ex(M):
    return abs(exact_det([[int(x) for x in r] for r in M]))

cur = load(os.path.join(D, "solution.txt"))
G = cur @ cur.T
vals, cnt = np.unique(G[~np.eye(N, dtype=bool)], return_counts=True)
print("best gram offdiag hist", dict(zip(vals.astype(int), cnt)))
print("row sums", cur.sum(1).astype(int), "col sums", cur.sum(0).astype(int))
print("sing vals", np.round(np.linalg.svd(cur, compute_uv=False), 2))
gbest = ex(cur)

# exhaustive circulants: first row (0, c1..c22), c1 fixed = +1 w.l.o.g.? (negation symmetry) -> fix c1=1
j = np.arange(1, 23)
k = np.arange(1, 12)
Cs = np.cos(2 * np.pi * np.outer(j, k) / 23)
Sn = np.sin(2 * np.pi * np.outer(j, k) / 23)
B = 21
chunk = 1 << 17
low = ((np.arange(chunk)[:, None] >> np.arange(17)[None, :]) & 1) * 2.0 - 1
lowC, lowS, lowsum = low @ Cs[5:], low @ Sn[5:], low.sum(1)
top = []
for hi in range(1 << 4):
    h = np.array([1.0] + [((hi >> b) & 1) * 2.0 - 1 for b in range(4)])
    re = lowC + h @ Cs[:5]
    im = lowS + h @ Sn[:5]
    ld = np.log(np.maximum(re * re + im * im, 1e-300)).sum(1) + np.log(np.maximum(np.abs(lowsum + h.sum()), 1e-300))
    idx = np.argsort(ld)[-3:]
    for i in idx:
        top.append((ld[i], hi, int(i)))
top.sort(reverse=True)
print("top circulant dets", ["%.5e" % np.exp(t[0]) for t in top[:8]])
for t in top[:3]:
    ld, hi, i = t
    row = [0, 1] + [((hi >> b) & 1) * 2 - 1 for b in range(4)] + [int(x) for x in low[i]]
    M = np.array([np.roll(row, s) for s in range(N)], dtype=float)
    v = ex(M)
    print("circ", v, "rowsum", sum(row), "row", row)
    if t is top[0]:
        save(M, os.path.join(D, "circ_best.txt"))
    if v > gbest:
        gbest = v
        save(M, os.path.join(D, "solution.txt"))
        print("NEW BEST")
print("gbest", gbest)
