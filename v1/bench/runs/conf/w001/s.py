import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
N = 178
TL = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
rng = np.random.default_rng(seed)
t0 = time.process_time()

def energy(a):
    c = np.correlate(a, a, 'full')[N:]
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

def save(a, E):
    Ex = exact(a)
    assert Ex == E, (Ex, E)
    s = ''.join('+' if x > 0 else '-' for x in a)
    with open(os.path.join(D, 'solution.txt'), 'w') as f:
        f.write(s + '\n')
    print("saved E=%d score=%d t=%.1f" % (E, 15842000000 // E, time.process_time() - t0), flush=True)

def load():
    try:
        s = ''.join(open(os.path.join(D, 'solution.txt')).read().split())
        a = np.array([1 if ch == '+' else -1 for ch in s], dtype=np.int64)
        return a, energy(a)
    except Exception:
        return None, 10**18

gbest, gE = load()
print("loaded E", gE, flush=True)

# ---- Legendre family exhaustive ----
def primes(lo, hi):
    return [p for p in range(lo, hi) if all(p % q for q in range(2, int(p**0.5) + 1))]
cands = []
for p in primes(120, 260):
    qr = set((i * i) % p for i in range(1, p))
    base = np.array([1] + [1 if i in qr else -1 for i in range(1, p)], dtype=np.int64)
    for z in (1, -1):
        base[0] = z
        for r in range(p):
            a = base[(np.arange(N) + r) % p]
            E = energy(a)
            cands.append((E, p, r, z))
            if E < gE:
                gE = E; gbest = a.copy(); save(gbest, gE)
cands.sort()
print("legendre top", cands[:8], "t=%.1f" % (time.process_time() - t0), flush=True)

# ---- tabu search ----
ks = np.arange(1, N)
J = np.arange(N)[:, None]
im = J - ks[None, :]
im[im < 0] = N
ip = J + ks[None, :]
ip[ip >= N] = N
ap = np.zeros(N + 1)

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
        m = dd.min()
        js = np.flatnonzero(dd == m)
        j = js[rng.integers(len(js))] if len(js) > 1 else js[0]
        c -= 2.0 * a[j] * S[j]
        a[j] = -a[j]
        E += int(m)
        tab[j] = it + rng.integers(N // 12, N // 4)
        if E < bestE:
            bestE = E; besta = a.copy()
            if E < gE:
                gE = E; gbest = a.astype(np.int64).copy(); save(gbest, gE)
        if (it & 255) == 0 and time.process_time() - t0 > TL:
            break
    return besta.astype(np.int64), bestE, it

tot = 0
rounds = 0
cur = gbest.copy(); curE = gE
while time.process_time() - t0 < TL:
    u = rng.random()
    if u < 0.5:
        st = gbest.copy()
    elif u < 0.85:
        st = cur.copy()
    else:
        E_, p, r, z = cands[rng.integers(0, 30)]
        qr = set((i * i) % p for i in range(1, p))
        base = np.array([z] + [1 if i in qr else -1 for i in range(1, p)], dtype=np.int64)
        st = base[(np.arange(N) + r) % p]
    nf = int(rng.integers(3, 16))
    st[rng.choice(N, nf, replace=False)] *= -1
    b, bE, n = tabu(st, int(rng.integers(1500, 5000)))
    tot += n; rounds += 1
    if bE <= curE or rng.random() < 0.2:
        cur, curE = b, bE
print("rounds", rounds, "iters", tot, "gE", gE, "t=%.1f" % (time.process_time() - t0), flush=True)
