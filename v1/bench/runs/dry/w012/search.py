import sys, time, os
import numpy as np

N = 23
HERE = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 1
MODE = sys.argv[3] if len(sys.argv) > 3 else 'paley'
rng = np.random.default_rng(SEED)
t0 = time.process_time()
BESTF = os.path.join(HERE, 'best.txt')
BESTV = os.path.join(HERE, 'best.val')

def exact_det(M):
    M = [[int(x) for x in row] for row in M]
    n = len(M); sign = 1; prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            piv = -1
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    piv = i; break
            if piv < 0:
                return 0
            M[k], M[piv] = M[piv], M[k]; sign = -sign
        mk = M[k]
        for i in range(k + 1, n):
            mi = M[i]
            for j in range(k + 1, n):
                mi[j] = (mi[j] * mk[k] - mi[k] * mk[j]) // prev
        prev = mk[k]
    return sign * M[n - 1][n - 1]

gbest = 0
if os.path.exists(BESTV):
    gbest = int(open(BESTV).read().strip())

def save(M):
    global gbest
    d = abs(exact_det(M))
    if d > gbest:
        gbest = d
        with open(BESTF, 'w') as f:
            for r in M:
                f.write(' '.join(str(int(x)) for x in r) + '\n')
        open(BESTV, 'w').write(str(d))
        print('saved', d, 't=%.1f' % (time.process_time() - t0), flush=True)

def paley_start(variant):
    q = 23
    res = set((x * x) % q for x in range(1, q))
    C = np.zeros((24, 24))
    for i in range(q):
        for j in range(q):
            if i != j:
                C[i + 1, j + 1] = 1 if ((i - j) % q) in res else -1
    C[0, 1:] = 1
    C[1:, 0] = -1
    if variant & 1:
        C = C.T.copy()
    i, j = 0, 1
    rows = [1] + list(range(2, 24))
    cols = [0] + list(range(2, 24))
    M = C[np.ix_(rows, cols)].copy()
    if variant & 2:
        M[0, :] *= -1
    M[0, 0] = 0
    assert all(M[k, k] == 0 for k in range(N))
    return M

def random_start():
    M = rng.choice([-1.0, 1.0], size=(N, N))
    np.fill_diagonal(M, 0)
    return M

def tabu(M, tend, tenure=(8, 30)):
    M = M.copy()
    sgn, ld = np.linalg.slogdet(M)
    if sgn == 0:
        return
    Inv = np.linalg.inv(M)
    best = ld
    save(M)
    tab = np.zeros((N, N), dtype=np.int64)
    eye = np.eye(N, dtype=bool)
    it = 0
    last_imp = 0
    while True:
        it += 1
        if (it & 255) == 0:
            if time.process_time() - t0 > tend:
                return
            Inv = np.linalg.inv(M)
            ld = np.linalg.slogdet(M)[1]
        G = np.abs(1.0 - 2.0 * M * Inv.T)
        G[eye] = -1.0
        lg = np.log(np.maximum(G, 1e-300))
        allowed = (tab <= it) | (ld + lg > best + 1e-9)
        G2 = np.where(allowed & (G > 1e-4), G, -1.0)
        # small noise to break ties
        G2 = G2 * (1.0 + 1e-3 * rng.random((N, N)))
        idx = int(np.argmax(G2))
        i, j = divmod(idx, N)
        if G2[i, j] <= 0:
            return
        a = M[i, j]
        d = -2.0 * a
        den = 1.0 + d * Inv[j, i]
        Inv = Inv - (d / den) * np.outer(Inv[:, i], Inv[j, :])
        M[i, j] = -a
        ld += np.log(abs(den))
        tab[i, j] = it + rng.integers(tenure[0], tenure[1])
        if ld > best + 1e-9:
            best = ld
            last_imp = it
            save(M)
        if it - last_imp > 20000:
            return

if MODE == 'paley':
    for v in range(4):
        M = paley_start(v)
        print('start', v, abs(exact_det(M)), flush=True)
        tabu(M, TL * (v + 1) / 4)
elif MODE == 'best':
    M = np.array([[float(x) for x in l.split()] for l in open(BESTF)])
    while time.process_time() - t0 < TL:
        P = M.copy()
        # perturb
        for _ in range(int(rng.integers(3, 12))):
            i, j = rng.integers(0, N, 2)
            if i != j:
                P[i, j] *= -1
        tabu(P, min(TL, time.process_time() - t0 + 4.0), tenure=(5, 60))
        M = np.array([[float(x) for x in l.split()] for l in open(BESTF)])
else:
    while time.process_time() - t0 < TL:
        tabu(random_start(), min(TL, time.process_time() - t0 + 2.5))
print('gbest', gbest, 'log10 bound', 11.5 * np.log10(22))
