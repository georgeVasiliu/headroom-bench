import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np

n = 23
D = os.path.dirname(os.path.abspath(__file__))
mode = sys.argv[1]            # random | paley | ils
T = float(sys.argv[2])
seed = int(sys.argv[3])
out = os.path.join(D, sys.argv[4])
rng = np.random.default_rng(seed)
t0 = time.process_time()
off = ~np.eye(n, dtype=bool)
ii, jj = np.nonzero(off)

def logdet(M):
    s, l = np.linalg.slogdet(M)
    return l if s != 0 else -1e9

def rowopt(M):
    changed = True
    while changed:
        changed = False
        for axis in (0, 1):
            for i in range(n):
                try:
                    I = np.linalg.inv(M)
                except np.linalg.LinAlgError:
                    return M
                c = I[:, i] if axis == 0 else I[i, :]
                cc = c.copy(); cc[i] = 0
                if np.abs(cc).sum() > 1 + 1e-9:
                    old = M[i, :].copy() if axis == 0 else M[:, i].copy()
                    r = np.where(cc > 0, 1.0, np.where(cc < 0, -1.0, old))
                    r[i] = 0
                    if axis == 0: M[i, :] = r
                    else: M[:, i] = r
                    changed = True
    return M

def twoflip(M):
    I = np.linalg.inv(M)
    d = -2 * M[ii, jj]
    a = 1 + d * I[jj, ii]
    X = I[jj[:, None], ii[None, :]]
    R = np.abs(np.outer(a, a) - np.outer(d, d) * X * X.T)
    np.fill_diagonal(R, 0)
    k = int(np.argmax(R))
    p, q = divmod(k, len(ii))
    if R[p, q] > 1 + 1e-7:
        M[ii[p], jj[p]] *= -1
        M[ii[q], jj[q]] *= -1
        return True
    return False

def descend(M, two=True):
    while True:
        M = rowopt(M)
        if not two or not twoflip(M):
            return M

def randM():
    M = rng.choice([-1.0, 1.0], size=(n, n)); np.fill_diagonal(M, 0); return M

def paleyM():
    qr = {(x * x) % 23 for x in range(1, 23)}
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                M[i, j] = 1.0 if (j - i) % 23 in qr else -1.0
    k = int(rng.integers(3, 30))
    for _ in range(k):
        i, j = rng.integers(0, n, 2)
        if i != j: M[i, j] *= -1
    return M

def save(M):
    with open(out, "w") as f:
        for r in M:
            f.write(" ".join(str(int(v)) for v in r) + "\n")

def load(path):
    return np.array([[float(x) for x in l.split()] for l in open(path) if l.strip()])

best = -1e9
if mode in ("random", "paley"):
    r1, r2 = [], []
    while time.process_time() - t0 < T:
        M = randM() if mode == "random" else paleyM()
        if logdet(M) < -1e8: continue
        M = descend(M, two=False); l1 = logdet(M)
        M = descend(M, two=True); l2 = logdet(M)
        r1.append(l1); r2.append(l2)
        if l2 > best + 1e-9:
            best = l2; save(M)
    r1 = np.array(r1); r2 = np.array(r2)
    print(mode, "runs", len(r1))
    print("rowopt det: median %.4g max %.4g" % (np.exp(np.median(r1)), np.exp(r1.max())))
    print("2flip  det: median %.4g max %.4g" % (np.exp(np.median(r2)), np.exp(r2.max())))
    print("median gain ratio %.4f" % np.exp(np.median(r2 - r1)))
else:
    src = os.path.join(D, sys.argv[5])
    kmin, kmax = int(sys.argv[6]), int(sys.argv[7])
    B = load(src); best = logdet(B); cur = B.copy(); lc = best
    it = 0; imp = 0; stall = 0
    while time.process_time() - t0 < T:
        it += 1
        M = cur.copy()
        k = int(rng.integers(kmin, kmax + 1))
        for _ in range(k):
            p = int(rng.integers(0, len(ii)))
            M[ii[p], jj[p]] *= -1
        if logdet(M) < -1e8: continue
        M = descend(M)
        l = logdet(M)
        if l >= lc - 1e-9:
            if l > lc + 1e-9: stall = 0
            cur = M; lc = l
        else:
            stall += 1
            if stall > 300:
                cur = B.copy(); lc = best; stall = 0
        if l > best + 1e-9:
            best = l; B = M.copy(); save(B); imp += 1
            print("it %d det %.6g" % (it, np.exp(l)), flush=True)
    print("ils iters", it, "improvements", imp)
print("best det %.6g  frac of bound %.4f" % (np.exp(best), np.exp(best) / 2.32e15))
