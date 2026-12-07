import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
import sys, time
import numpy as np

N = 178
M = 177
D = os.path.dirname(os.path.abspath(__file__))
SOL = os.path.join(D, "solution.txt")
POP = os.path.join(D, "pop_skew.npy")
TL1 = float(sys.argv[1])
TL2 = float(sys.argv[2])
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
rng = np.random.default_rng(seed)
t0 = time.process_time()

def energy(a):
    ai = np.asarray(a).astype(np.int64)
    n = len(ai)
    c = np.correlate(ai, ai, 'full')[n:]
    return int((c * c).sum())

def save(a):
    with open(SOL, 'w') as f:
        f.write(''.join('+' if x > 0 else '-' for x in a) + '\n')

class LS:
    def __init__(s, n):
        s.n = n
        J = np.arange(n)[:, None]
        K = np.arange(1, n)[None, :]
        s.IP = n + J + K
        s.IM = n + J - K
        s.ROWS = []
        s.COLS = []
        for j in range(n):
            r = np.array([i for i in range(n) if i != j])
            s.ROWS.append(r)
            s.COLS.append(np.abs(r - j) - 1)

    def setup(s, a):
        n = s.n
        s.a = a.copy()
        ap = np.zeros(3 * n)
        ap[n:2 * n] = s.a
        s.T = s.a[:, None] * (ap[s.IP] + ap[s.IM])
        s.C = 0.5 * s.T.sum(0)
        s.rowsq = (s.T * s.T).sum(1)
        s.E = float(s.C @ s.C)

    def flip(s, j):
        T = s.T; a = s.a
        s.C -= 2.0 * T[j]
        aj = a[j]
        r = s.ROWS[j]; c = s.COLS[j]
        old = T[r, c]
        new = old - 2.0 * aj * a[r]
        T[r, c] = new
        s.rowsq[r] += new * new - old * old
        T[j] = -T[j]
        a[j] = -aj

    def tabu(s, a, iters, mn, ex):
        n = s.n
        s.setup(a)
        E = s.E
        best = E
        besta = s.a.copy()
        tab = np.zeros(n, dtype=np.int64)
        tens = rng.integers(mn, mn + ex + 1, size=iters)
        noise = rng.random((iters, n)) * 0.5
        for it in range(iters):
            Ej = E - 4.0 * (s.T @ s.C) + 4.0 * s.rowsq
            vals = np.where((tab > it) & (Ej >= best), np.inf, Ej) + noise[it]
            j = int(vals.argmin())
            E = float(Ej[j])
            s.flip(j)
            tab[j] = it + 1 + tens[it]
            if E < best:
                best = E
                besta = s.a.copy()
        return besta, int(round(best))

    def tabu_skew(s, a, iters, mn, ex):
        n = s.n
        c = (n - 1) // 2
        h = c
        ar = np.arange(h)
        kc = n - 2 - 2 * ar
        s.setup(a)
        E = s.E
        best = E
        besta = s.a.copy()
        tab = np.zeros(h, dtype=np.int64)
        tens = rng.integers(mn, mn + ex + 1, size=iters)
        noise = rng.random((iters, h)) * 0.5
        for it in range(iters):
            U = s.T[:h] + s.T[n - 1:c:-1]
            U[ar, kc] -= 2.0 * s.a[:h] * s.a[n - 1:c:-1]
            Ej = E - 4.0 * (U @ s.C) + 4.0 * (U * U).sum(1)
            vals = np.where((tab > it) & (Ej >= best), np.inf, Ej) + noise[it]
            j = int(vals.argmin())
            E = float(Ej[j])
            s.flip(j)
            s.flip(n - 1 - j)
            tab[j] = it + 1 + tens[it]
            if E < best:
                best = E
                besta = s.a.copy()
        return besta, int(round(best))

LM = LS(M)
LN = LS(N)

s0 = ''.join(open(SOL).read().split())
gbest_a = np.array([1.0 if ch == '+' else -1.0 for ch in s0])
gbest = energy(gbest_a)

def consider(b, e):
    global gbest, gbest_a
    if e < gbest:
        assert energy(b) == e, (energy(b), e)
        gbest = e
        gbest_a = b.copy()
        save(b)
        print("%.1fs new best E=%d F=%.4f" % (time.process_time() - t0, e, N * N / 2.0 / e), flush=True)

def extend(a, iters=500):
    res = []
    for z in (1.0, -1.0):
        for side in (0, 1):
            x = np.concatenate(([z], a)) if side == 0 else np.concatenate((a, [z]))
            b, e = LN.tabu(x, iters, 8, 8)
            consider(b, e)
            res.append((e, b))
    res.sort(key=lambda t: t[0])
    return res[0]

c = (M - 1) // 2
h = c
SG = np.array([(-1.0) ** i for i in range(1, c + 1)])

def mkskew(half):
    # half: length c+1, indices 0..c
    a = np.empty(M)
    a[:c + 1] = half
    a[c + 1:] = SG * half[c - 1::-1]
    return a

PS = 30
if os.path.exists(POP):
    pop = list(np.load(POP))
    pope = [energy(p) for p in pop]
else:
    pop = []; pope = []
sbest = min(pope) if pope else 10 ** 9
gens = 0
while time.process_time() - t0 < TL1:
    if len(pop) < PS:
        half = rng.choice([-1.0, 1.0], size=c + 1)
    else:
        def pick():
            i, k = rng.integers(0, len(pop), size=2)
            return pop[i] if pope[i] <= pope[k] else pop[k]
        if rng.random() < 0.9:
            p1 = pick(); p2 = pick()
            m = rng.random(c + 1) < 0.5
            half = np.where(m, p1[:c + 1], p2[:c + 1])
        else:
            half = pick()[:c + 1].copy()
        fl = rng.random(c + 1) < 1.0 / (c + 1)
        half = np.where(fl, -half, half)
    iters = int(rng.integers(h, 3 * h + 1))
    b, e = LM.tabu_skew(mkskew(half), iters, max(2, iters // 10), max(2, iters // 50))
    gens += 1
    if e < sbest:
        assert energy(b) == e, (energy(b), e)
        sbest = e
        print("%.1fs skew best E=%d F177=%.4f" % (time.process_time() - t0, e, M * M / 2.0 / e), flush=True)
        extend(b)
    if len(pop) < PS:
        pop.append(b); pope.append(e)
    else:
        w = int(np.argmax(pope))
        dup = any((e == pe) and np.array_equal(b, p) for p, pe in zip(pop, pope))
        if e <= pope[w] and not dup:
            pop[w] = b; pope[w] = e
    if gens % 300 == 0:
        np.save(POP, np.array(pop))
if pop:
    np.save(POP, np.array(pop))
print("phase1 gens", gens, "skew best/worst", min(pope) if pope else None, max(pope) if pope else None,
      "gbest", gbest, "cpu", time.process_time() - t0, flush=True)

# phase 2: ILS in full space around global best
g2 = 0
pool = [(gbest, gbest_a.copy())]
while time.process_time() - t0 < TL2:
    e0, a0 = pool[int(rng.integers(0, len(pool)))]
    child = a0.copy()
    nf = int(rng.integers(1, 7))
    idx = rng.choice(N, size=nf, replace=False)
    child[idx] = -child[idx]
    iters = int(rng.integers(100, 400))
    mn = int(rng.integers(4, 20))
    b, e = LN.tabu(child, iters, mn, mn)
    g2 += 1
    consider(b, e)
    if e <= max(p[0] for p in pool) or len(pool) < 6:
        if not any(e == p[0] and np.array_equal(b, p[1]) for p in pool):
            pool.append((e, b))
            pool.sort(key=lambda t: t[0])
            pool = pool[:6]
print("phase2 gens", g2, "gbest", gbest, "pool", [p[0] for p in pool], "cpu", time.process_time() - t0)
