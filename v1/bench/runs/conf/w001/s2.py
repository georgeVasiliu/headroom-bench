import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
N = 178
M = int(sys.argv[1])
TS = float(sys.argv[2])
TP = float(sys.argv[3])
seed = int(sys.argv[4])
rng = np.random.default_rng(seed)
t0 = time.process_time()
el = lambda: time.process_time() - t0

def energy(a):
    n = len(a)
    c = np.correlate(a, a, 'full')[n:]
    return int(np.dot(c, c))

def exact(a):
    a = [int(x) for x in a]
    E = 0
    for k in range(1, N):
        c = 0
        for i in range(N - k):
            c += a[i] * a[i + k]
        E += c * c
    return E

def tostr(a):
    return ''.join('+' if x > 0 else '-' for x in a)

def save(a, E):
    Ex = exact(a)
    assert Ex == E and len(a) == N, (Ex, E)
    with open(os.path.join(D, 'solution.txt'), 'w') as f:
        f.write(tostr(a) + '\n')
    print("saved E=%d score=%d t=%.1f" % (E, 15842000000 // E, el()), flush=True)

s = ''.join(open(os.path.join(D, 'solution.txt')).read().split())
gbest = np.array([1 if ch == '+' else -1 for ch in s], dtype=np.int64)
gE = energy(gbest)
print("loaded E", gE, flush=True)

# pool of 178 candidates (persisted)
pool = {}
PF = os.path.join(D, 'pool.txt')
if os.path.exists(PF):
    for ln in open(PF):
        ln = ln.strip()
        if len(ln) == N:
            a = np.array([1 if ch == '+' else -1 for ch in ln], dtype=np.int64)
            pool[ln] = energy(a)

def pool_add(a):
    global gE, gbest
    E = energy(a)
    pool[tostr(a)] = E
    if E < gE:
        gE = E; gbest = a.copy(); save(gbest, gE)
    return E

def pool_write():
    items = sorted(pool.items(), key=lambda x: x[1])[:40]
    with open(PF, 'w') as f:
        for k, v in items:
            f.write(k + '\n')

def to178(a):
    best = None
    if len(a) == N + 1:
        cs = [a[1:], a[:-1]]
    else:
        cs = [np.concatenate([a, [z]]) for z in (1, -1)] + [np.concatenate([[z], a]) for z in (1, -1)]
    for c in cs:
        E = pool_add(np.array(c, dtype=np.int64))
        if best is None or E < best:
            best = E
    return best

# ---------- skew-symmetric tabu, length M ----------
m = (M - 1) // 2
H = m + 1
ke = np.arange(2, M, 2)            # even shifts
Jh = np.arange(H)[:, None]
sim = Jh - ke[None, :]
sim[sim < 0] = M
sip = Jh + ke[None, :]
sip[sip >= M] = M
for j in range(m):
    k = M - 1 - 2 * j              # partner shift: exclude
    sip[j, k // 2 - 1] = M
w = np.full(H, 4.0); w[m] = 2.0
w2 = w * w
sgn = np.array([(-1) ** (m - j) for j in range(m)], dtype=np.float64)  # a[M-1-j] = sgn[j]*a[j]
sap = np.zeros(M + 1)

def mk(h):
    a = np.zeros(M)
    a[:H] = h
    a[M - 1 - np.arange(m)] = sgn * a[:m]
    return a

sgE = 10**18; sgbest = None
SF = os.path.join(D, "skew%d.txt" % M)
if os.path.exists(SF):
    _s = open(SF).read().strip()
    sgbest = np.array([1.0 if ch == "+" else -1.0 for ch in _s])
    sgE = energy(mk(sgbest))
    print("loaded skew", sgE, flush=True)

def stabu(h, iters, TLim):
    global sgE, sgbest
    a = mk(h)
    c = np.correlate(a, a, 'full')[M:][1::2].copy()
    E = int(np.dot(c, c))
    tab = np.zeros(H, dtype=np.int64)
    bestE = E; besth = a[:H].copy()
    lo, hi = max(2, H // 12), H // 4
    for it in range(1, iters + 1):
        sap[:M] = a
        S = sap[sim] + sap[sip]
        d = -2.0 * w * a[:H] * (S @ c) + w2 * np.einsum('ij,ij->i', S, S)
        allowed = (tab < it) | (E + d < sgE)
        dd = np.where(allowed, d, 1e18)
        mn = dd.min()
        js = np.flatnonzero(dd == mn)
        j = js[rng.integers(len(js))] if len(js) > 1 else js[0]
        c -= w[j] * a[j] * S[j]
        a[j] = -a[j]
        if j < m:
            a[M - 1 - j] = -a[M - 1 - j]
        E += int(mn)
        tab[j] = it + rng.integers(lo, hi)
        if E < bestE:
            bestE = E; besth = a[:H].copy()
            if E < sgE:
                sgE = E; sgbest = besth.copy()
        if (it & 255) == 0 and el() > TLim:
            break
    return besth, bestE, it

tot = 0; rounds = 0
cur0 = sgbest
cur = None; curE = 10**18
while el() < TS:
    u = rng.random()
    if sgbest is None or u < (0.25 if cur0 is None else 0.08):
        st = rng.choice([-1.0, 1.0], H)
    else:
        st = (sgbest if (u < 0.65 or cur is None) else cur).copy()
        nf = int(rng.integers(2, 9))
        st[rng.choice(H, nf, replace=False)] *= -1
    b, bE, n = stabu(st, int(rng.integers(2000, 6000)), TS)
    tot += n; rounds += 1
    full = mk(b).astype(np.int64)
    assert energy(full) == bE
    if bE < sgE * 1.08:
        to178(full)
    if bE <= curE or rng.random() < 0.2:
        cur, curE = b, bE
print("skew rounds", rounds, "iters", tot, "skewE", sgE, "MF %.3f" % (M * M / 2.0 / sgE), "pool best", min(pool.values()) if pool else None, "t=%.1f" % el(), flush=True)
pool_write()
if sgbest is not None:
    open(SF, "w").write(tostr(sgbest) + "\n")

# ---------- full tabu polish, length N ----------
ks = np.arange(1, N)
J = np.arange(N)[:, None]
im = J - ks[None, :]
im[im < 0] = N
ip = J + ks[None, :]
ip[ip >= N] = N
ap = np.zeros(N + 1)
TL = TS + TP

def tabu(a, iters):
    global gE, gbest
    a = a.astype(np.float64).copy()
    c = np.correlate(a, a, 'full')[N:].copy()
    E = int(np.dot(c, c))
    tab = np.zeros(N, dtype=np.int64)
    bestE = E; besta = a.copy()
    for it in range(1, iters + 1):
        ap[:N] = a
        S = ap[im] + ap[ip]
        d = -4.0 * a * (S @ c) + 4.0 * np.einsum('ij,ij->i', S, S)
        allowed = (tab < it) | (E + d < gE)
        dd = np.where(allowed, d, 1e18)
        mn = dd.min()
        js = np.flatnonzero(dd == mn)
        j = js[rng.integers(len(js))] if len(js) > 1 else js[0]
        c -= 2.0 * a[j] * S[j]
        a[j] = -a[j]
        E += int(mn)
        tab[j] = it + rng.integers(N // 12, N // 4)
        if E < bestE:
            bestE = E; besta = a.copy()
            if E < gE:
                gE = E; gbest = a.astype(np.int64).copy(); save(gbest, gE)
        if (it & 255) == 0 and el() > TL:
            break
    return besta.astype(np.int64), bestE, it

ptot = 0
while el() < TL and pool:
    items = sorted(pool.items(), key=lambda x: x[1])[:8]
    k, v = items[min(int(rng.integers(0, 8)) if rng.random() < 0.5 else 0, len(items) - 1)]
    st = np.array([1 if ch == '+' else -1 for ch in k], dtype=np.int64)
    if rng.random() < 0.6:
        st[rng.choice(N, int(rng.integers(1, 6)), replace=False)] *= -1
    b, bE, n = tabu(st, int(rng.integers(1000, 3000)))
    ptot += n
    pool[tostr(b)] = bE
pool_write()
if sgbest is not None:
    open(SF, "w").write(tostr(sgbest) + "\n")
print("polish iters", ptot, "gE", gE, "pool top", sorted(pool.values())[:6], "t=%.1f" % el(), flush=True)
