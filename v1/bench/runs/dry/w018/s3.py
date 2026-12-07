import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify import exact_det
N = 23
D = os.path.dirname(os.path.abspath(__file__))
cyc = [int(x) for x in sys.argv[1].split(",")]
T = float(sys.argv[2]); seed = int(sys.argv[3]); steps = int(sys.argv[4])
assert sum(cyc) == N
rng = np.random.default_rng(seed)
t0 = time.process_time(); w0 = time.time()

def load(p):
    return np.array([[int(x) for x in l.split()] for l in open(p) if l.strip()], dtype=float)
def save(M, p):
    with open(p, "w") as f:
        for r in M:
            f.write(" ".join(str(int(x)) for x in r) + "\n")
def ex(M):
    return abs(exact_det([[int(x) for x in r] for r in M]))

g = np.zeros(N, dtype=int); pos = 0
for c in cyc:
    for t in range(c):
        g[pos + t] = pos + (t + 1) % c
    pos += c
P = -np.ones((N, N), dtype=int); orbs = []
for i in range(N):
    for j in range(N):
        if i != j and P[i, j] < 0:
            a, b = i, j; oi = []; oj = []
            while P[a, b] < 0:
                P[a, b] = len(orbs); oi.append(a); oj.append(b)
                a, b = g[a], g[b]
            orbs.append((np.array(oi), np.array(oj)))
K = len(orbs)
print("cycles", cyc, "params", K, flush=True)
gbest = ex(load(os.path.join(D, "solution.txt")))
lg = np.log(gbest)
classbest = -1e9; runs = 0; finals = []
while time.process_time() - t0 < T and time.time() - w0 < 4 * T:
    runs += 1
    x = rng.choice([-1.0, 1.0], size=K)
    M = x[P]; M[np.arange(N), np.arange(N)] = 0
    s, ld = np.linalg.slogdet(M)
    if s == 0: ld = -50.0
    bl = ld; bM = M.copy()
    for st in range(steps):
        temp = 0.5 * (0.02 / 0.5) ** (st / steps)
        k = rng.integers(K); oi, oj = orbs[k]
        M[oi, oj] *= -1
        s, l2 = np.linalg.slogdet(M)
        if s == 0: l2 = -50.0
        if l2 >= ld or rng.random() < np.exp((l2 - ld) / temp):
            ld = l2
            if ld > bl:
                bl = ld; bM = M.copy()
        else:
            M[oi, oj] *= -1
    finals.append(bl)
    if bl > classbest:
        classbest = bl; save(bM, os.path.join(D, "cls_%s.txt" % sys.argv[1].replace(",", "_")))
    if bl > lg + 1e-9:
        v = ex(bM)
        if v > gbest:
            gbest = v; lg = np.log(v); save(bM, os.path.join(D, "solution.txt"))
            print("NEW BEST", v, "t=%.1f" % (time.process_time() - t0), flush=True)
finals = np.sort(np.array(finals))[::-1]
print("runs", runs, "top finals", ["%.5e" % np.exp(v) for v in finals[:6]])
print("gbest", gbest)
