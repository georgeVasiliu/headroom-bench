import numpy as np, sys, time
t0 = time.process_time()
D = sys.path[0]
LIMIT = float(sys.argv[1])
seed = int(sys.argv[2])
start = sys.argv[3]
rng = np.random.default_rng(seed)
n = 23
M0 = np.array([[int(x) for x in l.split()] for l in open(D + '/' + start) if l.strip()], float)
try:
    gbest = float(open(D + '/best_val.txt').read())
except Exception:
    gbest = 0.0
eye = np.eye(n, dtype=bool)

def save(M, d):
    global gbest
    if d > gbest * (1 + 1e-10):
        gbest = d
        with open(D + '/cand_ls.txt', 'w') as f:
            for r in M:
                f.write(' '.join(str(int(x)) for x in r) + '\n')
        open(D + '/best_val.txt', 'w').write(repr(float(d)))
        print('new best', d, 'cpu', time.process_time() - t0, flush=True)

M = M0.copy()
restart = 0
while time.process_time() - t0 < LIMIT:
    if restart > 0:
        if restart % 3 == 0:
            M = rng.choice([-1.0, 1.0], size=(n, n)); M[eye] = 0
        else:
            M = M0.copy()
            k = rng.integers(3, 30)
            for _ in range(k):
                i, j = rng.integers(n), rng.integers(n)
                if i != j: M[i, j] = -M[i, j]
        if abs(np.linalg.det(M)) < 1:
            continue
    restart += 1
    Ainv = np.linalg.inv(M)
    d = abs(np.linalg.det(M))
    tabu = np.zeros((n, n), dtype=np.int64)
    lbest = d
    stall = 0
    it = 0
    while stall < 1500 and time.process_time() - t0 < LIMIT:
        it += 1
        R = 1 - 2 * M * Ainv.T
        aR = np.abs(R)
        aR[eye] = -1
        ok = (tabu <= it) | (aR * d > gbest * (1 + 1e-9))
        aR[~ok] = -1
        f = int(np.argmax(aR))
        i, j = divmod(f, n)
        r = R[i, j]
        if abs(r) < 1e-6:
            break
        delta = -2 * M[i, j]
        Ainv = Ainv - (delta / r) * np.outer(Ainv[:, i], Ainv[j, :])
        M[i, j] = -M[i, j]
        d *= abs(r)
        tabu[i, j] = it + rng.integers(8, 40)
        if it % 50 == 0:
            Ainv = np.linalg.inv(M)
            d = abs(np.linalg.det(M))
        if d > lbest * (1 + 1e-10):
            lbest = d; stall = 0
            if d > gbest * (1 + 1e-10):
                save(M, abs(np.linalg.det(M)))
        else:
            stall += 1
    print('restart', restart, 'local best', lbest, flush=True) if restart <= 8 or restart % 20 == 0 else None
print('gbest', gbest, 'restarts', restart)
