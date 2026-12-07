import os, sys, time, itertools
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
gbest = ex(load(os.path.join(D, "solution.txt")))

def circ_best_by_sum(m):
    """for each row sum s, best log prod_{k!=0}|lambda_k| and the row (c_1..c_{m-1})"""
    nb = m - 1
    j = np.arange(1, m); ks = np.arange(1, (m - 1) // 2 + 1)
    Cs = np.cos(2 * np.pi * np.outer(j, ks) / m); Sn = np.sin(2 * np.pi * np.outer(j, ks) / m)
    alt = (-1.0) ** j
    L = min(16, nb); H = nb - L
    low = ((np.arange(1 << L)[:, None] >> np.arange(L)[None, :]) & 1) * 2.0 - 1
    lC, lS, lsum, lalt = low @ Cs[H:], low @ Sn[H:], low.sum(1), low @ alt[H:]
    groups = {int(v): np.nonzero(lsum == v)[0] for v in np.unique(lsum)}
    best = {}
    for hi in range(1 << H):
        h = np.array([((hi >> b) & 1) * 2.0 - 1 for b in range(H)])
        re = lC + h @ Cs[:H]; im = lS + h @ Sn[:H]
        ld = np.log(np.maximum(re * re + im * im, 1e-300)).sum(1)
        if m % 2 == 0:
            ld = ld + np.log(np.maximum(np.abs(lalt + h @ alt[:H]), 1e-300))
        hs = int(h.sum())
        for v, idx in groups.items():
            a = idx[np.argmax(ld[idx])]
            s = v + hs
            if s not in best or ld[a] > best[s][0]:
                best[s] = (ld[a], [int(x) for x in h] + [int(x) for x in low[a]])
    return best

for m in [int(x) for x in sys.argv[1].split(",")]:
    f = N - m
    t0 = time.process_time()
    best = circ_best_by_sum(m)
    # enumerate quotient: u = ones (wlog), v in +-1^f, K zero-diag +-1 f x f
    offs = [(a, b) for a in range(f) for b in range(f) if a != b]
    cands = []
    for vbits in itertools.product([-1.0, 1.0], repeat=f):
        for kb in itertools.product([-1.0, 1.0], repeat=len(offs)):
            K = np.zeros((f, f))
            for (a, b), val in zip(offs, kb):
                K[a, b] = val
            cands.append((np.array(vbits), K))
    Q = np.zeros((len(cands), f + 1, f + 1))
    for t, (v, K) in enumerate(cands):
        Q[t, 0, 1:] = np.sqrt(m); Q[t, 1:, 0] = np.sqrt(m) * v; Q[t, 1:, 1:] = K
    d0 = np.linalg.det(Q)
    Q[:, 0, 0] = 1.0
    d1 = np.linalg.det(Q) - d0
    res = []
    for s, (ld, row) in best.items():
        dq = np.abs(d0 + s * d1); a = int(np.argmax(dq))
        if dq[a] > 0:
            res.append((ld + np.log(dq[a]), s, a, row))
    res.sort(key=lambda r: -r[0])
    print("m", m, "f", f, "top", [("%.5e" % np.exp(r[0]), r[1]) for r in res[:4]], "cpu %.1f" % (time.process_time() - t0), flush=True)
    tot, s, a, row = res[0]
    v, K = cands[a]
    M = np.zeros((N, N))
    c = [0] + row
    for i in range(m):
        for jj in range(m):
            M[i, jj] = c[(jj - i) % m]
    M[:m, m:] = 1; M[m:, :m] = v[:, None]; M[m:, m:] = K
    val = ex(M)
    print("  exact", val)
    save(M, os.path.join(D, "bord_%d.txt" % m))
    if val > gbest:
        gbest = val; save(M, os.path.join(D, "solution.txt")); print("  NEW BEST")
print("gbest", gbest)
