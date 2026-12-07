import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
import sys, time
import numpy as np

N = 178
D = os.path.dirname(os.path.abspath(__file__))
SOL = os.path.join(D, "solution.txt")
POP = os.path.join(D, "pop.npy")
TL = float(sys.argv[1])
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
MULT = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
rng = np.random.default_rng(seed)
t0 = time.process_time()

def energy(a):
    ai = a.astype(np.int64)
    c = np.correlate(ai, ai, 'full')[N:]
    return int((c * c).sum())

def save(a):
    with open(SOL, 'w') as f:
        f.write(''.join('+' if x > 0 else '-' for x in a) + '\n')

J = np.arange(N)[:, None]
K = np.arange(1, N)[None, :]
IP = N + J + K
IM = N + J - K
ROWS = []
COLS = []
for j in range(N):
    r = np.array([i for i in range(N) if i != j])
    ROWS.append(r)
    COLS.append(np.abs(r - j) - 1)

s = open(SOL).read().split()
cur = np.array([1.0 if ch == '+' else -1.0 for ch in ''.join(s)])
gbest = energy(cur)
gbest_a = cur.copy()

def tabu(a, iters):
    global gbest, gbest_a
    a = a.copy()
    ap = np.zeros(3 * N)
    ap[N:2 * N] = a
    T = a[:, None] * (ap[IP] + ap[IM])
    C = 0.5 * T.sum(0)
    rowsq = (T * T).sum(1)
    E = float(C @ C)
    best = E
    besta = a.copy()
    tab = np.zeros(N, dtype=np.int64)
    mn = max(2, iters // 10)
    ex = max(2, iters // 50)
    tens = rng.integers(mn, mn + ex + 1, size=iters)
    noise = rng.random((iters, N)) * 0.5
    for it in range(iters):
        Ej = E - 4.0 * (T @ C) + 4.0 * rowsq
        vals = np.where((tab > it) & (Ej >= best), np.inf, Ej) + noise[it]
        j = int(vals.argmin())
        C -= 2.0 * T[j]
        E = float(Ej[j])
        aj = a[j]
        r = ROWS[j]; c = COLS[j]
        old = T[r, c]
        new = old - 2.0 * aj * a[r]
        T[r, c] = new
        rowsq[r] += new * new - old * old
        T[j] = -T[j]
        a[j] = -aj
        tab[j] = it + 1 + tens[it]
        if E < best:
            best = E
            besta = a.copy()
    best = int(round(best))
    if best < gbest:
        e2 = energy(besta)
        assert e2 == best, (e2, best)
        gbest = best
        gbest_a = besta.copy()
        save(besta)
        print("%.1fs new best E=%d F=%.4f" % (time.process_time() - t0, best, N * N / 2.0 / best), flush=True)
    return besta, best

def iters_rand():
    return int(rng.integers(N // 2, 3 * N // 2 + 1) * MULT)

PS = 30
if os.path.exists(POP):
    pop = list(np.load(POP))
    pope = [energy(p) for p in pop]
else:
    pop = []
    pope = []
gens = 0
lastsave = t0
while time.process_time() - t0 < TL:
    if len(pop) < PS:
        child = rng.choice([-1.0, 1.0], size=N)
    else:
        # tournament selection
        def pick():
            i, k = rng.integers(0, len(pop), size=2)
            return pop[i] if pope[i] <= pope[k] else pop[k]
        if rng.random() < 0.9:
            p1 = pick(); p2 = pick()
            m = rng.random(N) < 0.5
            child = np.where(m, p1, p2)
        else:
            child = pick().copy()
        fl = rng.random(N) < 1.0 / N
        child = np.where(fl, -child, child)
    b, e = tabu(child, iters_rand())
    gens += 1
    if len(pop) < PS:
        pop.append(b); pope.append(e)
    else:
        w = int(np.argmax(pope))
        dup = any((e == pe) and (np.array_equal(b, p) or np.array_equal(b, -p)) for p, pe in zip(pop, pope))
        if e <= pope[w] and not dup:
            pop[w] = b; pope[w] = e
    if time.process_time() - lastsave > 5:
        np.save(POP, np.array(pop))
        lastsave = time.process_time()
np.save(POP, np.array(pop))
print("gens", gens, "gbest", gbest, "pop best/worst", min(pope), max(pope), "cpu", time.process_time() - t0)
