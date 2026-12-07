import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify import exact_det

N = 23
D = os.path.dirname(os.path.abspath(__file__))
mode = sys.argv[1]
T = float(sys.argv[2])
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
rng = np.random.default_rng(seed)
t0 = time.process_time(); w0 = time.time()
offd = ~np.eye(N, dtype=bool)

def load(p):
    return np.array([[int(x) for x in l.split()] for l in open(p) if l.strip()], dtype=float)

def save(M, p):
    with open(p, "w") as f:
        for r in M:
            f.write(" ".join(str(int(x)) for x in r) + "\n")

def ex(M):
    return abs(exact_det([[int(x) for x in r] for r in M]))

def paley():
    q = 23
    sq = {(x * x) % q for x in range(1, q)}
    chi = lambda a: 0 if a % q == 0 else (1 if a % q in sq else -1)
    C = np.zeros((24, 24))
    C[0, 1:] = 1
    C[1:, 0] = -1
    for i in range(q):
        for j in range(q):
            C[i + 1, j + 1] = chi(i - j)
    return C

def paley_start():
    C = paley()
    # random signings / choice of deleted row i, column j
    i, j = rng.choice(24, 2, replace=False)
    rows = [r for r in range(24) if r != i]
    cols = [c for c in range(24) if c != j]
    # row j pairs with column i
    rows_o = [r for r in rows if r != j] + [j]
    cols_o = [c for c in cols if c != i] + [i]
    M = C[np.ix_(rows_o, cols_o)].copy()
    M[N - 1, N - 1] = 0
    assert (np.diag(M) == 0).all() and (M[offd] != 0).all()
    return M

def climb(M):
    for _it in range(400):
        s, ld = np.linalg.slogdet(M)
        if s == 0:
            i, j = rng.integers(N, size=2)
            if i != j:
                M[i, j] = -M[i, j]
            continue
        Inv = np.linalg.inv(M)
        F = np.abs(1 - 2 * M * Inv.T)
        F[~offd] = 0
        k = np.argmax(F)
        if F.flat[k] <= 1 + 1e-9:
            # try pair flips in the same row: det factor via 2x2
            return M, ld
        i, j = divmod(k, N)
        M[i, j] = -M[i, j]
    return M, np.linalg.slogdet(M)[1]

best_path = os.path.join(D, "best_%s.txt" % mode)
gbest = 0
if os.path.exists(os.path.join(D, "solution.txt")):
    gbest = ex(load(os.path.join(D, "solution.txt")))

def consider(M, ld, tag):
    global gbest
    if ld > np.log(max(gbest, 1)) + 1e-9:
        v = ex(M)
        if v > gbest:
            gbest = v
            save(M, os.path.join(D, "solution.txt"))
            print(tag, "new best", v, "t=%.1f" % (time.process_time() - t0), flush=True)

if mode == "rand":
    res = []
    while time.process_time() - t0 < T and time.time() - w0 < 3 * T:
        M = rng.choice([-1.0, 1.0], size=(N, N)); M[~offd] = 0
        M, ld = climb(M); res.append(ld); consider(M, ld, "rand")
    res = np.array(res)
    print("rand starts", len(res), "max det %.4e mean %.4e" % (np.exp(res.max()), np.exp(res.mean())))
elif mode == "paley":
    res = []
    for _ in range(20):
        M = paley_start()
        print("raw paley det %.4e" % abs(np.linalg.det(M)))
        M, ld = climb(M); res.append(ld); consider(M, ld, "paley")
    print("paley climbed", ["%.4e" % np.exp(x) for x in res])
elif mode == "ils":
    cur = load(os.path.join(D, sys.argv[5] if len(sys.argv) > 5 else "solution.txt")); _, curld = np.linalg.slogdet(cur)
    bestld = curld; it = 0
    temp = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02
    while time.process_time() - t0 < T and time.time() - w0 < 3 * T:
        it += 1
        M = cur.copy()
        k = rng.integers(2, 7)
        for _ in range(k):
            i, j = rng.integers(N, size=2)
            if i != j:
                M[i, j] = -M[i, j]
        M, ld = climb(M)
        if ld >= curld or rng.random() < np.exp((ld - curld) / temp):
            cur, curld = M, ld
        consider(M, ld, "ils")
    print("ils iters", it, "cur %.4e" % np.exp(curld))
print("gbest", gbest, "bound 21^11*sqrt44 = %.4e" % (21**11 * 44**0.5))
