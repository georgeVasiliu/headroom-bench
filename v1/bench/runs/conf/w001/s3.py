import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
N = 178
TL = float(sys.argv[1])
t0 = time.process_time()
el = lambda: time.process_time() - t0

def energy(a):
    c = np.correlate(a, a, 'full')[N:]
    return int(np.dot(c, c))
def tostr(a):
    return ''.join('+' if x > 0 else '-' for x in a)
s = ''.join(open(os.path.join(D, 'solution.txt')).read().split())
gbest = np.array([1 if ch == '+' else -1 for ch in s], dtype=np.int64)
gE = energy(gbest)

def primes(lo, hi):
    return [p for p in range(lo, hi) if all(p % q for q in range(2, int(p**0.5) + 1))]
cands = []
for p in primes(130, 230):
    qr = set((i * i) % p for i in range(1, p))
    base = np.array([1] + [1 if i in qr else -1 for i in range(1, p)], dtype=np.int64)
    for z in (1, -1):
        base[0] = z
        for r in range(p):
            a = base[(np.arange(N) + r) % p]
            cands.append((energy(a), tostr(a)))
cands = sorted(set(cands))
print("ncands", len(cands), [c[0] for c in cands[:5]], flush=True)

ks = np.arange(1, N)
J = np.arange(N)[:, None]
im = J - ks[None, :]; im[im < 0] = N
ip = J + ks[None, :]; ip[ip >= N] = N
ap = np.zeros(N + 1)

def descend(a):
    a = a.astype(np.float64).copy()
    c = np.correlate(a, a, 'full')[N:].copy()
    E = int(np.dot(c, c))
    while True:
        ap[:N] = a
        S = ap[im] + ap[ip]
        d = -4.0 * a * (S @ c) + 4.0 * np.einsum('ij,ij->i', S, S)
        j = int(np.argmin(d))
        if d[j] >= 0:
            return a.astype(np.int64), E
        c -= 2.0 * a[j] * S[j]
        a[j] = -a[j]
        E += int(d[j])

res = []
n = 0
for E0, st in cands:
    if el() > TL:
        break
    a = np.array([1 if ch == '+' else -1 for ch in st], dtype=np.int64)
    b, E = descend(a)
    n += 1
    res.append((E, E0))
    if E < gE:
        assert energy(b) == E
        gE = E; gbest = b
        open(os.path.join(D, 'solution.txt'), 'w').write(tostr(b) + '\n')
        print("saved", E, "from", E0, 15842000000 // E, flush=True)
res.sort()
print("descended", n, "best", res[:10], "t=%.1f" % el(), flush=True)
