import sys, time, os, math
import numpy as np

N = 23
HERE = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1])
SEED = int(sys.argv[2])
STEPS = int(sys.argv[3])
T0 = float(sys.argv[4]); T1 = float(sys.argv[5])
FROMBEST = len(sys.argv) > 6 and sys.argv[6] == 'best'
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

gbest = int(open(BESTV).read().strip()) if os.path.exists(BESTV) else 0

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

eye = np.eye(N, dtype=bool)

def greedy(M):
    Inv = np.linalg.inv(M)
    while True:
        G = np.abs(1.0 - 2.0 * M * Inv.T)
        G[eye] = 0
        idx = int(np.argmax(G)); i, j = divmod(idx, N)
        if G[i, j] <= 1.0 + 1e-9:
            break
        M[i, j] = -M[i, j]
        Inv = np.linalg.inv(M)
    return M

def sa(M):
    M = M.copy()
    Inv = np.linalg.inv(M)
    R = rng.integers(0, N, size=(STEPS, 2))
    U = np.log(rng.random(STEPS))
    ratio = (T1 / T0) ** (1.0 / STEPS)
    T = T0
    for s in range(STEPS):
        T *= ratio
        i = R[s, 0]; j = R[s, 1]
        if i == j:
            continue
        a = M[i, j]
        den = 1.0 - 2.0 * a * Inv[j, i]
        g = abs(den)
        if g < 1e-3:
            continue
        if g >= 1.0 or math.log(g) > T * U[s]:
            Inv -= (-2.0 * a / den) * np.outer(Inv[:, i], Inv[j, :])
            M[i, j] = -a
            if (s & 1023) == 0:
                Inv = np.linalg.inv(M)
    return greedy(M)

if len(sys.argv) > 7:
    B = np.array([[float(x) for x in l.split()] for l in open(BESTF)])
    G = (B @ B.T).astype(int)
    print('Gram offdiag value counts', np.unique(G[~eye], return_counts=True))
    G2 = (B.T @ B).astype(int)
    print('Gram2 offdiag value counts', np.unique(G2[~eye], return_counts=True))
    print('sym agreement', int(np.sum(B == B.T)) - N, 'skew', int(np.sum(B == -B.T)) - N)

res = []
while time.process_time() - t0 < TL:
    if FROMBEST:
        M = np.array([[float(x) for x in l.split()] for l in open(BESTF)])
    else:
        M = rng.choice([-1.0, 1.0], size=(N, N)); np.fill_diagonal(M, 0)
        if abs(np.linalg.det(M)) < 1:
            continue
    M = sa(M)
    ld = np.linalg.slogdet(M)[1]
    res.append(ld)
    if ld > math.log(gbest) + 1e-9 if gbest else True:
        save(M)
res.sort(reverse=True)
print('runs', len(res), 'top', [round(math.exp(x) / 1e15, 4) for x in res[:8]], 'median', round(math.exp(res[len(res)//2]) / 1e15, 4) if res else None)
print('gbest', gbest)
