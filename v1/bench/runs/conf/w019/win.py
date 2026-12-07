import sys, time, os
import numpy as np
N = 178
D = os.path.dirname(os.path.abspath(__file__))
T0 = time.process_time()
budget = float(sys.argv[1]); W = int(sys.argv[2]); mode = sys.argv[3]; seed = int(sys.argv[4])
rng = np.random.default_rng(seed)
L = 360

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
def record(a, E, tag=''):
    global gbest, gE
    if E < gE:
        assert energy(a) == E
        gE = E; gbest = a.copy(); save(a, best_file)
        print('improved E', E, 'F %.4f' % (N * N / 2 / E), tag, 't %.1f' % (time.process_time() - T0), flush=True)

M = 1 << W
BITS = (((np.arange(M)[:, None] >> np.arange(W)[None, :]) & 1) * 2 - 1).astype(np.float32)   # M x W

def opt_window(a, pos):
    """exhaustively optimise positions pos (len W) of a; returns (bestE, new a)"""
    X = np.empty((M, N), dtype=np.float32)
    X[:] = a.astype(np.float32)
    X[:, pos] = BITS
    best = (1e18, None)
    CH = 8192
    for s in range(0, M, CH):
        F = np.fft.rfft(X[s:s + CH], n=L, axis=1)
        Pw = (F.real ** 2 + F.imag ** 2)
        c = np.fft.irfft(Pw, n=L, axis=1)[:, 1:N]
        e = (c * c).sum(axis=1)
        i = int(e.argmin())
        if e[i] < best[0]:
            best = (float(e[i]), s + i)
    b = a.copy(); b[pos] = BITS[best[1]].astype(np.int64)
    return energy(b), b

def legendre(p, r, l0=1):
    leg = -np.ones(p, dtype=np.int64)
    for x in range(1, p):
        leg[x * x % p] = 1
    leg[0] = l0
    return leg[(np.arange(N) + r) % p]

if mode == 'ends':
    # free end bits around a Legendre core
    cnt = 0
    for (p, r) in [(163, 33), (163, 34), (173, 39), (167, 39), (163, 32), (179, 43), (167, 38), (163, 31), (163, 35)]:
        for l0 in (1, -1):
            a = legendre(p, r, l0)
            E0 = energy(a)
            for i in range(0, W + 1, 3):
                pos = np.concatenate([np.arange(i), np.arange(N - (W - i), N)]).astype(np.int64)
                E, b = opt_window(a, pos)
                cnt += 1
                print('ends', p, r, l0, 'pre', i, E0, '->', E, 't %.1f' % (time.process_time() - T0), flush=True)
                record(b, E, 'ends')
                if time.process_time() - T0 > budget: break
            if time.process_time() - T0 > budget: break
        if time.process_time() - T0 > budget: break
else:
    a = gbest.copy(); E = gE
    it = 0; nimp = 0
    while time.process_time() - T0 < budget:
        it += 1
        u = rng.random()
        if u < 0.35:
            s = int(rng.integers(0, N - W + 1)); pos = np.arange(s, s + W)
        elif u < 0.6:
            i = int(rng.integers(0, W + 1))
            pos = np.concatenate([np.arange(i), np.arange(N - (W - i), N)]).astype(np.int64)
            if it > 20:   # jitter: random positions near ends
                near = np.concatenate([np.arange(0, 30), np.arange(N - 30, N)])
                pos = np.sort(rng.choice(near, W, replace=False))
        else:
            pos = np.sort(rng.choice(N, W, replace=False))
        E2, b = opt_window(a, pos)
        if E2 < E:
            nimp += 1
            print('win improve', E, '->', E2, 'kind %.2f' % u, 'nchanged', int((a != b).sum()), flush=True)
            a = b; E = E2; record(a, E, 'win')
    print('iters', it, 'improvements', nimp)
print('final best E', gE, 'F %.4f' % (N * N / 2 / gE), 'cpu %.1f' % (time.process_time() - T0))
