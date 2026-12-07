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

def legendre_starts():
    res = []
    for p in (163, 167, 173, 179, 181, 191, 193):
        q = set((i * i) % p for i in range(1, p))
        leg = np.array([1.0] + [1.0 if i in q else -1.0 for i in range(1, p)])
        for r in range(p):
            a = leg[(np.arange(N) + r) % p]
            res.append((energy(a), a))
    res.sort(key=lambda x: x[0])
    return res

starts = legendre_starts()
print('best legendre E', starts[0][0], 'F', N * N / 2 / starts[0][0], flush=True)
if starts[0][0] < gE:
    gbest = starts[0][1].copy(); gE = starts[0][0]; save(gbest)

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

runs = 0; tot = 0; si = 0
cur = gbest.copy(); curE = gE
while time.process_time() - t0 < TL:
    r = rng.random()
    if r < 0.15 and si < len(starts):
        a = starts[si][1].copy(); si += 1
    elif r < 0.25:
        a = rng.choice([-1.0, 1.0], N)
    else:
        a = (gbest if rng.random() < 0.5 else cur).copy()
        fl = rng.choice(N, PERT, replace=False)
        a[fl] = -a[fl]
    ba, bE, it = tabu(a)
    runs += 1; tot += it
    if bE <= curE or rng.random() < 0.1:
        cur = ba; curE = bE
    if runs % 5 == 0:
        print('run', runs, 'its', tot, 'last', bE, 'best', gE, 'F', N * N / 2 / gE, 't', time.process_time() - t0, flush=True)
assert abs(energy(gbest) - gE) < 1e-6
print('done runs', runs, 'its', tot, 'best', gE, 'F', N * N / 2 / gE)
