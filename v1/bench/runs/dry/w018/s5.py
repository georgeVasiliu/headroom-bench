import os, sys, time, itertools
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify import exact_det
N = 23; m = 11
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
w = np.exp(2j * np.pi * np.outer(np.arange(m), np.arange(1, 6)) / m)  # j x k
Ab = ((np.arange(1024)[:, None] >> np.arange(10)[None, :]) & 1) * 2.0 - 1
Ab = np.hstack([np.zeros((1024, 1)), Ab])       # a_0 = 0
Bb = ((np.arange(2048)[:, None] >> np.arange(11)[None, :]) & 1) * 2.0 - 1
ak = Ab @ w; bk = Bb @ w; sA = Ab.sum(1); sB = Bb.sum(1)
def circ(c, tr):
    X = np.array([[c[(j - i) % m] for j in range(m)] for i in range(m)], dtype=float)
    return X.T if tr else X
allres = []
for s1, ca, s2, cb in itertools.product([1, -1], [0, 1], [1, -1], [0, 1]):
    dk = s1 * (np.conj(ak) if ca else ak); ck = s2 * (np.conj(bk) if cb else bk)
    ld = np.zeros((1024, 2048))
    for k in range(5):
        ld += 2 * np.log(np.maximum(np.abs((ak[:, k] * dk[:, k])[:, None] - (bk[:, k] * ck[:, k])[None, :]), 1e-300))
    p = sA[:, None]; q = sB[None, :]; r = s2 * sB[None, :]; t = s1 * sA[:, None]
    bq = np.zeros((1024, 2048)); bestuv = None
    q0s = []
    for x2, y1, y2 in itertools.product([1, -1], repeat=3):
        q0s.append((np.abs((r * y2 - t * y1) - x2 * (p * y2 - q * y1)), (1, x2, y1, y2)))
    stack = np.stack([z[0] for z in q0s]); bq = stack.max(0)
    tot = ld + np.log(np.maximum(11 * bq, 1e-300))
    idx = int(np.argmax(tot)); ia, ib = divmod(idx, 2048)
    uv = q0s[int(np.argmax(stack[:, ia, ib]))][1]
    A = circ(Ab[ia], 0); B = circ(Bb[ib], 0)
    Dm = s1 * circ(Ab[ia], ca); C = s2 * circ(Bb[ib], cb)
    M = np.zeros((N, N))
    M[:m, :m] = A; M[:m, m:2*m] = B; M[m:2*m, :m] = C; M[m:2*m, m:2*m] = Dm
    M[:m, 22] = uv[0]; M[m:2*m, 22] = uv[1]; M[22, :m] = uv[2]; M[22, m:2*m] = uv[3]
    v = ex(M)
    print("variant D=%+dA%s C=%+dB%s pred %.5e exact %d sA %d sB %d" % (s1, "^T" if ca else "", s2, "^T" if cb else "", np.exp(tot.flat[idx]), v, sA[ia], sB[ib]), flush=True)
    if v > gbest:
        gbest = v; save(M, os.path.join(D, "solution.txt")); print("  NEW BEST", flush=True)
print("gbest", gbest)
