import os, sys, time, itertools
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify import exact_det
N = 23; m = 11
D = os.path.dirname(os.path.abspath(__file__))
T = float(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2]))
t0 = time.process_time(); w0 = time.time()
def load(p):
    return np.array([[int(x) for x in l.split()] for l in open(p) if l.strip()], dtype=float)
def save(M, p):
    with open(p, "w") as f:
        for r in M:
            f.write(" ".join(str(int(x)) for x in r) + "\n")
def ex(M):
    return abs(exact_det([[int(x) for x in r] for r in M]))
gbest = ex(load(os.path.join(D, "solution.txt")))
w = np.exp(2j * np.pi * np.outer(np.arange(m), np.arange(1, 6)) / m)
Ab = ((np.arange(1024)[:, None] >> np.arange(10)[None, :]) & 1) * 2.0 - 1
Ab = np.hstack([np.zeros((1024, 1)), Ab])
Bb = ((np.arange(2048)[:, None] >> np.arange(11)[None, :]) & 1) * 2.0 - 1
ak = Ab @ w; bk = Bb @ w; sA = Ab.sum(1); sB = Bb.sum(1)
UV = list(itertools.product([1, -1], repeat=3))
def q0(p, q, r, t):
    return np.stack([np.abs((r * y2 - t * y1) - x2 * (p * y2 - q * y1)) for x2, y1, y2 in UV])
def circ(c):
    return np.array([[c[(j - i) % m] for j in range(m)] for i in range(m)], dtype=float)
def build(ia, ib, ic, id_):
    st = q0(sA[ia], sB[ib], sB[ic], sA[id_]); x2, y1, y2 = UV[int(np.argmax(st))]
    M = np.zeros((N, N))
    M[:m, :m] = circ(Ab[ia]); M[:m, m:22] = circ(Bb[ib]); M[m:22, :m] = circ(Bb[ic]); M[m:22, m:22] = circ(Ab[id_])
    M[:m, 22] = 1; M[m:22, 22] = x2; M[22, :m] = y1; M[22, m:22] = y2
    return M
def stepAD(ib, ic):
    ld = np.zeros((1024, 1024))
    for k in range(5):
        ld += 2 * np.log(np.maximum(np.abs(ak[:, k][:, None] * ak[:, k][None, :] - bk[ib, k] * bk[ic, k]), 1e-300))
    ld += np.log(np.maximum(q0(sA[:, None], sB[ib], sB[ic], sA[None, :]).max(0), 1e-300))
    i = int(np.argmax(ld)); return divmod(i, 1024) + (ld.flat[i],)
def stepBC(ia, id_):
    ld = np.zeros((2048, 2048))
    for k in range(5):
        ld += 2 * np.log(np.maximum(np.abs(ak[ia, k] * ak[id_, k] - bk[:, k][:, None] * bk[:, k][None, :]), 1e-300))
    ld += np.log(np.maximum(q0(sA[ia], sB[:, None], sB[None, :], sA[id_]).max(0), 1e-300))
    i = int(np.argmax(ld)); return divmod(i, 2048) + (ld.flat[i],)
finals = []
while time.process_time() - t0 < T and time.time() - w0 < 3 * T:
    ib, ic = rng.integers(2048, size=2); prev = -1e9
    for sweep in range(20):
        ia, id_, l1 = stepAD(ib, ic)
        ib, ic, l2 = stepBC(ia, id_)
        if l2 <= prev + 1e-9: break
        prev = l2
    val = np.log(11) + l2
    finals.append(val)
    if val > np.log(gbest) + 1e-9:
        M = build(ia, ib, ic, id_); v = ex(M)
        print("cand pred %.5e exact %d" % (np.exp(val), v), flush=True)
        if v > gbest:
            gbest = v; save(M, os.path.join(D, "solution.txt")); print("NEW BEST", flush=True)
    print("restart final %.5e sweeps %d cpu %.1f" % (np.exp(val), sweep + 1, time.process_time() - t0), flush=True)
print("gbest", gbest)
