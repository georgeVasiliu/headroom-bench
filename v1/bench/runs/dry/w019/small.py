import numpy as np, sys, time
# smaller relatives: raw tabu from random starts, compare with circulant optimum
t0 = time.process_time()
rng = np.random.default_rng(5)
def run(n, T):
    eye = np.eye(n, dtype=bool)
    gbest = 0; gM = None
    tend = time.process_time() + T
    while time.process_time() < tend:
        M = rng.choice([-1.0, 1.0], size=(n, n)); M[eye] = 0
        if abs(np.linalg.det(M)) < 0.5: continue
        Ainv = np.linalg.inv(M); d = abs(np.linalg.det(M))
        tabu = np.zeros((n, n), dtype=np.int64); lbest = d; stall = 0; it = 0
        while stall < 300:
            it += 1
            R = 1 - 2 * M * Ainv.T
            aR = np.abs(R); aR[eye] = -1
            aR[tabu > it] = -1
            i, j = divmod(int(np.argmax(aR)), n)
            r = R[i, j]
            if abs(r) < 1e-6: break
            Ainv = Ainv - (-2 * M[i, j] / r) * np.outer(Ainv[:, i], Ainv[j, :])
            M[i, j] = -M[i, j]; d *= abs(r)
            tabu[i, j] = it + rng.integers(5, 25)
            if it % 40 == 0:
                Ainv = np.linalg.inv(M); d = abs(np.linalg.det(M))
            if d > lbest * (1 + 1e-9):
                lbest = d; stall = 0
                if d > gbest * (1 + 1e-9):
                    gbest = d; gM = M.copy()
            else: stall += 1
    return gbest, gM
for n, T in ((7, 2), (11, 5), (15, 8)):
    g, M = run(n, T)
    print(n, 'tabu best', round(g))
    G = (M @ M.T).astype(int)
    vals, cnt = np.unique(G[~np.eye(n, dtype=bool)], return_counts=True)
    print(' gram offdiag', dict(zip(vals.tolist(), cnt.tolist())))
    print(' row sums', M.sum(1).astype(int).tolist(), 'skew part count', int((M == -M.T).sum() - n) // 2, 'of', n * (n - 1) // 2)
    if n == 15:
        print(M.astype(int))
