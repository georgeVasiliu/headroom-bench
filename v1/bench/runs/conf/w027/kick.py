import sys, time, os
import numpy as np
N = 178
D = os.path.dirname(os.path.abspath(__file__))
SOL = os.path.join(D, 'solution.txt')
TL = float(sys.argv[1]); seed = int(sys.argv[2])
STALL = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
PERT = int(sys.argv[4]) if len(sys.argv) > 4 else 12
rng = np.random.default_rng(seed)
t0 = time.process_time()

def energy(a):
    c = np.correlate(a, a, 'full')[N:]
    return float(c @ c)

def load():
    s = ''.join(open(SOL).read().split())
    return np.array([1.0 if ch == '+' else -1.0 for ch in s])

def save(a):
    with open(SOL + '.tmp', 'w') as f:
        f.write(''.join('+' if x > 0 else '-' for x in a) + '\n')
    os.replace(SOL + '.tmp', SOL)

gbest = load(); gE = energy(gbest)
print('start E', gE, flush=True)

def isprime(x):
    return x > 1 and all(x % d for d in range(2, int(x ** 0.5) + 1))

def legv(p):
    q = set((i * i) % p for i in range(1, p))
    return np.array([0.0] + [1.0 if i in q else -1.0 for i in range(1, p)])

def legendre_starts():
    res = []
    per = []
    for p in range(149, 212):
        if isprime(p):
            l = legv(p)
            for s in (1.0, -1.0):
                x = l.copy(); x[0] = s; per.append(x)
    for (p, q) in ((7, 23), (3, 59), (3, 61), (5, 37), (11, 17), (5, 31), (3, 53), (13, 13), (5, 41), (7, 29), (3, 67), (5, 33), (11, 15), (13, 15)):
        L = p * q
        lp = legv(p) if isprime(p) else None; lq = legv(q) if isprime(q) else None
        if lp is None or lq is None: continue
        i = np.arange(L)
        for sp in (1.0, -1.0):
            for sq in (1.0, -1.0):
                for mode in (0, 1):
                    x = lp[i % p] * lq[i % q]
                    x[i % p == 0] = sp * (lq[i[i % p == 0] % q] if mode else 1.0)
                    x[i % q == 0] = sq * (lp[i[i % q == 0] % p] if mode else 1.0)
                    x[x == 0] = 1.0
                    per.append(x)
    for x in per:
        L = len(x)
        for r in range(L):
            a = x[(np.arange(N) + r) % L]
            res.append((energy(a), L, a))
    res.sort(key=lambda z: z[0])
    return res

starts = legendre_starts()
print('n starts', len(starts), 'top', [(s[0], s[1]) for s in starts[:15]], flush=True)
if starts[0][0] < gE:
    gbest = starts[0][2].copy(); gE = starts[0][0]; save(gbest)

idx = np.arange(N)

def build(a):
    T = np.zeros((N, N))
    for k in range(1, N):
        T[k:, k] += a[:N - k]
        T[:N - k, k] += a[k:]
    C = np.zeros(N)
    C[1:] = np.correlate(a, a, 'full')[N:]
    S = (T * T).sum(1)
    return T, C, S

def tabu(a):
    global gbest, gE
    a = a.copy()
    T, C, S = build(a)
    E = float(C @ C)
    bE = E; ba = a.copy()
    tabu_until = np.zeros(N, dtype=np.int64)
    it = 0; last = 0
    while it - last < STALL:
        it += 1
        d = -4.0 * a * (T @ C) + 4.0 * S
        allowed = (tabu_until < it) | (E + d < bE)
        dd = np.where(allowed, d, np.inf)
        mn = dd.min()
        cand = np.flatnonzero(dd == mn)
        m = cand[0] if len(cand) == 1 else cand[rng.integers(len(cand))]
        # flip m
        C -= 2.0 * a[m] * T[m]
        a[m] = -a[m]
        ks = np.abs(idx - m)
        old = T[idx, ks]
        new = old + 2.0 * a[m]
        new[m] = 0.0; old[m] = 0.0
        T[idx, ks] = new
        T[m, 0] = 0.0
        S += new * new - old * old
        E += mn
        tabu_until[m] = it + rng.integers(6, 28)
        if E < bE:
            bE = E; ba = a.copy(); last = it
            if E < gE:
                gE = E; gbest = a.copy(); save(a)
        if (it & 255) == 0 and time.process_time() - t0 > TL:
            break
    return ba, bE, it

seen = set(); top = []
for (E0, L, a) in starts:
    key = a.tobytes()
    if key in seen or (-a).tobytes() in seen: continue
    seen.add(key); top.append((E0, a))
    if len(top) >= 150: break
res = {}; cnt = 0
while time.process_time() - t0 < TL:
    E0, a = top[int(rng.integers(len(top)) * rng.random())]
    a = a.copy()
    fl = rng.choice(N, int(rng.integers(2, 10)), replace=False)
    a[fl] = -a[fl]
    ba, bE, it = tabu(a)
    res[bE] = res.get(bE, 0) + 1; cnt += 1
    if cnt % 200 == 0:
        print(cnt, sorted(res.items())[:8], 'gbest', gE, 't', time.process_time() - t0, flush=True)
print('done', cnt, sorted(res.items())[:12], 'gbest', gE)
