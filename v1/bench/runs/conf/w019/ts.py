import sys, time, os
import numpy as np
N = 178
D = os.path.dirname(os.path.abspath(__file__))
T0 = time.process_time()
budget = float(sys.argv[1]); seed = int(sys.argv[2]); mode = sys.argv[3]
rng = np.random.default_rng(seed)

def energy(a):
    c = np.correlate(a, a, 'full')[N:]
    return int((c * c).sum())

def load(fn):
    s = ''.join(open(fn).read().split())
    return np.array([1 if ch == '+' else -1 for ch in s], dtype=np.int64)

def save(a, fn):
    open(fn, 'w').write(''.join('+' if x > 0 else '-' for x in a) + '\n')

best_file = os.path.join(D, 'solution.txt')
gbest = load(best_file); gE = energy(gbest)
print('start E', gE, 'F', N * N / 2 / gE)

def record(a, E):
    global gbest, gE
    if E < gE:
        gE = E; gbest = a.copy(); save(a, best_file)
        print('improved E', E, 'F %.4f' % (N * N / 2 / E), 't %.1f' % (time.process_time() - T0), flush=True)

def legendre_seeds():
    out = []
    for p in (163, 167, 173, 179, 181, 191):
        leg = -np.ones(p, dtype=np.int64)
        for x in range(1, p):
            leg[x * x % p] = 1
        for l0 in (1, -1):
            leg[0] = l0
            for r in range(p):
                idx = (np.arange(N) + r) % p
                a = leg[idx]
                out.append((energy(a), p, r, a.copy()))
    out.sort(key=lambda t: t[0])
    return out

# index tables
K = np.arange(1, N)
J = np.arange(N)[:, None]
I1 = J - K[None, :]; I2 = J + K[None, :]
V1 = (I1 >= 0); V2 = (I2 < N)
I1c = np.where(V1, I1, N); I2c = np.where(V2, I2, N)   # index N -> zero pad

def tabu(a, iters, tmin, textra):
    a = a.copy()
    P = np.zeros(N + 1, dtype=np.float64); P[:N] = a
    c = np.correlate(a, a, 'full')[N:].astype(np.float64)   # c[k-1] = C_k
    E = float((c * c).sum())
    tab = np.zeros(N, dtype=np.int64)
    bE = E; ba = a.copy()
    af = a.astype(np.float64)
    for it in range(1, iters + 1):
        S = P[I1c] + P[I2c]
        d = -4.0 * af * (S @ c) + 4.0 * np.einsum('ij,ij->i', S, S)
        cand = E + d
        ok = (tab < it) | (cand < bE)
        cand2 = np.where(ok, cand, 1e18)
        m = cand2.min()
        js = np.flatnonzero(cand2 == m)
        j = int(js[rng.integers(len(js))]) if len(js) > 1 else int(js[0])
        c -= 2.0 * af[j] * S[j]
        af[j] = -af[j]; P[j] = af[j]
        E = float(cand[j])
        tab[j] = it + tmin + int(rng.integers(textra + 1))
        if E < bE:
            bE = E; ba = af.astype(np.int64)
            record(ba, int(round(bE)))
        if (it & 255) == 0 and time.process_time() - T0 > budget:
            break
    return ba, int(round(bE))

if mode == 'leg':
    seeds = legendre_seeds()
    print('top legendre:', [(e, p, r) for e, p, r, _ in seeds[:8]], 't %.1f' % (time.process_time() - T0))
    starts = [s[3] for s in seeds[:int(sys.argv[7])]]
    record(seeds[0][3], seeds[0][0])
elif mode == 'rand':
    starts = []
else:
    starts = [gbest.copy()]
si = 0
log = []
while time.process_time() - T0 < budget:
    if mode == 'rand' or si >= len(starts):
        if mode != 'rand' and rng.random() < 0.7:
            a = gbest.copy()
            nf = int(rng.integers(4, 20))
            a[rng.choice(N, nf, replace=False)] *= -1
        else:
            a = rng.choice(np.array([-1, 1]), N)
    else:
        a = starts[si % len(starts)].copy()
    si += 1
    t1 = time.process_time()
    ba, bE = tabu(a, int(sys.argv[4]) if len(sys.argv) > 4 else 4000, int(sys.argv[5]), int(sys.argv[6]))
    log.append((energy(a), bE))
print('runs (startE,bestE):', log[:40], 'n', len(log))
print('final best E', gE, 'F %.4f' % (N * N / 2 / gE), 'cpu %.1f' % (time.process_time() - T0))
