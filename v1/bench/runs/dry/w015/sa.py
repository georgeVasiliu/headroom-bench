import os, sys
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import time, math, random
import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
N = 23
budget = float(sys.argv[1]); seed = int(sys.argv[2]); mode = sys.argv[3]
T0 = float(sys.argv[4]); T1 = float(sys.argv[5]); runlen = float(sys.argv[6])
random.seed(seed); np.random.seed(seed)

def exact_det(M):
    M = [[int(x) for x in row] for row in M]
    n = len(M); sign = 1; prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            piv = -1
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    piv = i; break
            if piv < 0: return 0
            M[k], M[piv] = M[piv], M[k]; sign = -sign
        mk = M[k]
        for i in range(k + 1, n):
            mi = M[i]
            for j in range(k + 1, n):
                mi[j] = (mi[j] * mk[k] - mi[k] * mk[j]) // prev
        prev = mk[k]
    return sign * M[n - 1][n - 1]

SF = os.path.join(D, "best_score.txt")
def cur_best():
    try: return int(open(SF).read().strip())
    except Exception: return 0
def save(M):
    d = abs(exact_det(M.tolist()))
    if d > cur_best():
        with open(os.path.join(D, "solution.txt"), "w") as f:
            for r in M.tolist():
                f.write(" ".join(str(int(x)) for x in r) + "\n")
        open(SF, "w").write(str(d))
        with open(os.path.join(D, "best_M.txt"), "w") as f:
            for r in M.tolist():
                f.write(" ".join(str(int(x)) for x in r) + "\n")
        print("NEW BEST", d, flush=True)
    return d

def start():
    if mode == "best" and os.path.exists(os.path.join(D, "best_M.txt")):
        M = np.loadtxt(os.path.join(D, "best_M.txt"))
        return M
    if mode == "paley":
        qr = set((x * x) % N for x in range(1, N))
        M = np.zeros((N, N))
        for i in range(N):
            for j in range(N):
                if i != j:
                    M[i, j] = 1 if ((j - i) % N) in qr else -1
        # perturb
        for _ in range(random.randint(3, 12)):
            i = random.randrange(N); j = random.randrange(N)
            if i != j: M[i, j] = -M[i, j]
    else:
        M = np.sign(np.random.rand(N, N) - 0.5)
        np.fill_diagonal(M, 0)
    while abs(np.linalg.det(M)) < 1:
        i = random.randrange(N); j = random.randrange(N)
        if i != j: M[i, j] = -M[i, j]
    return M

t_start = time.process_time()
gbest = 0.0
rnd = random.random; rr = random.randrange; exp = math.exp; log = math.log
while time.process_time() - t_start < budget:
    M = start()
    Inv = np.linalg.inv(M)
    ld = np.linalg.slogdet(M)[1]
    best_ld = ld; bestM = M.copy()
    t0 = time.process_time()
    it = 0
    T = T0
    while True:
        if it % 2000 == 0:
            el = time.process_time() - t0
            if el > runlen or time.process_time() - t_start > budget: break
            T = T0 * (T1 / T0) ** (el / runlen)
            if it % 20000 == 0:
                Inv = np.linalg.inv(M)
        it += 1
        i = rr(N); j = rr(N)
        if i == j: continue
        m = M[i, j]
        r = 1.0 - 2.0 * m * Inv[j, i]
        a = abs(r)
        if a < 1e-6: continue
        if a >= 1.0 or rnd() < exp(log(a) / T):
            Inv -= np.outer(Inv[:, i], Inv[j, :]) * (-2.0 * m / r)
            M[i, j] = -m
            ld += log(a)
            if ld > best_ld + 1e-9:
                best_ld = ld; bestM = M.copy()
    print("run end iters", it, "best_ld", round(best_ld, 4), "det~", "%.5e" % math.exp(best_ld), flush=True)
    if best_ld > gbest - 0.05:
        save(bestM)
    gbest = max(gbest, best_ld)
print("done", cur_best())
