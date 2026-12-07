import os
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
import sys, time
import numpy as np

N = 178
D = os.path.dirname(os.path.abspath(__file__))
SOL = os.path.join(D, "solution.txt")
POP = os.path.join(D, "pop_leg.npy")
TL = float(sys.argv[1])
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
rng = np.random.default_rng(seed)
t0 = time.process_time()

def energy(a):
    ai = np.asarray(a).astype(np.int64)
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

def tabu(a, iters, mn, ex):
    global gbest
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
        assert energy(besta) == best
        gbest = best
        save(besta)
        print("%.1fs new best E=%d F=%.4f" % (time.process_time() - t0, best, N * N / 2.0 / best), flush=True)
    return besta, best

PS = 24
if os.path.exists(POP):
    pop = list(np.load(POP))
    pope = [energy(p) for p in pop]
else:
    cands = []
    for p in range(131, 230):
        if any(p % q == 0 for q in range(2, int(p ** 0.5) + 1)):
            continue
        qr = set((x * x) % p for x in range(1, p))
        base = np.array([1.0] + [1.0 if x in qr else -1.0 for x in range(1, p)])
        for z in (1.0, -1.0):
            base[0] = z
            ext = np.tile(base, 4)
            for r in range(p):
                a = ext[r:r + N].copy()
                cands.append((energy(a), p, r, a))
    cands.sort(key=lambda x: x[0])
    print("legendre top:", [(c[0], c[1], c[2]) for c in cands[:12]], "t=%.1f" % (time.process_time() - t0), flush=True)
    pop = []; pope = []
    seen = set()
    for e, p, r, a in cands:
        key = (p, r)
        if key in seen:
            continue
        seen.add(key)
        if e < gbest:
            gbest = e; save(a)
        b, be = tabu(a, 400, 8, 8)
        pop.append(b); pope.append(be)
        if len(pop) >= PS:
            break
    print("after polish:", sorted(pope), "t=%.1f" % (time.process_time() - t0), flush=True)

gens = 0
while time.process_time() - t0 < TL:
    i, k = rng.integers(0, len(pop), size=2)
    i = i if pope[i] <= pope[k] else k
    child = pop[i].copy()
    nf = int(rng.integers(1, 9))
    idx = rng.choice(N, size=nf, replace=False)
    child[idx] = -child[idx]
    iters = int(rng.integers(100, 500))
    mn = int(rng.integers(4, 20))
    b, e = tabu(child, iters, mn, mn)
    gens += 1
    dup = any((e == pe) and (np.array_equal(b, p) or np.array_equal(b, -p)) for p, pe in zip(pop, pope))
    if not dup:
        if e <= pope[i]:
            pop[i] = b; pope[i] = e
        else:
            w = int(np.argmax(pope))
            if e < pope[w]:
                pop[w] = b; pope[w] = e
    if gens % 200 == 0:
        np.save(POP, np.array(pop))
np.save(POP, np.array(pop))
print("gens", gens, "gbest", gbest, "pop", sorted(pope)[:8], max(pope), "cpu", time.process_time() - t0)
