import sys, time, os
import numpy as np
N = 178
D = os.path.dirname(os.path.abspath(__file__))
T0 = time.process_time()
budget = float(sys.argv[1]); nseed = int(sys.argv[2]); mode = sys.argv[3]
rng = np.random.default_rng(5)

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
def record(a, E):
    global gbest, gE
    if E < gE:
        assert energy(a) == E
        gE = E; gbest = a.copy(); save(a, best_file)
        print('improved E', E, 'F %.4f' % (N * N / 2 / E), 't %.1f' % (time.process_time() - T0), flush=True)

def legendre_seeds():
    out = []
    for p in (149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199):
        leg = -np.ones(p, dtype=np.int64)
        for x in range(1, p):
            leg[x * x % p] = 1
        for l0 in (1, -1):
            leg[0] = l0
            for r in range(p):
                a = leg[(np.arange(N) + r) % p]
                out.append((energy(a), p, r, a.copy()))
    out.sort(key=lambda t: t[0])
    return out

K = np.arange(1, N)
Jc = np.arange(N)[:, None]
I1 = Jc - K[None, :]; I2 = Jc + K[None, :]
I1c = np.where(I1 >= 0, I1, N); I2c = np.where(I2 < N, I2, N)
IDX = np.arange(N)
AD = np.abs(IDX[:, None] - IDX[None, :])      # |j-l|
UP = IDX[:, None] < IDX[None, :]

def prep(a):
    af = a.astype(np.float64)
    P = np.zeros(N + 1); P[:N] = af
    Cx = np.zeros(N); Cx[1:] = np.correlate(a, a, 'full')[N:]
    Rx = np.zeros((N, N)); Rx[:, 1:] = af[:, None] * (P[I1c] + P[I2c])
    E = float((Cx * Cx).sum())
    c = Rx @ Cx
    G = Rx @ Rx.T
    g = np.diag(G).copy()
    s = np.outer(af, af)
    # A2[j,l] = C[|l-j|] - 2R[j,|l-j|] - 2R[l,|l-j|]
    A2 = Cx[AD] - 2 * Rx[IDX[:, None], AD] - 2 * Rx[IDX[None, :], AD]
    return af, Cx, Rx, E, c, G, g, s, A2

def best12(a):
    af, Cx, Rx, E, c, G, g, s, A2 = prep(a)
    e1 = E - 4 * c + 4 * g
    j1 = int(e1.argmin())
    lin = -4 * c + 4 * g
    e2 = E + lin[:, None] + lin[None, :] + 8 * G + 8 * s * A2 + 16
    e2 = np.where(UP, e2, 1e18)
    f = int(e2.argmin()); j2, l2 = divmod(f, N)
    if e1[j1] <= e2[j2, l2]:
        return e1[j1], (j1,)
    return e2[j2, l2], (j2, l2)

def best3(a, sample=None):
    af, Cx, Rx, E, c, G, g, s, A2 = prep(a)
    lin = -4 * c + 4 * g
    base2 = lin[:, None] + lin[None, :] + 8 * G     # over (l,m)
    P3base = s * A2                                   # s_lm*A2[l,m]
    bestE = 1e18; bt = None
    js = range(N - 2) if sample is None else sample
    for j in js:
        # arrays over (l,m)
        kjl = AD[j]                                   # |l-j| per l
        RT = Rx[:, kjl]                               # RT[m, l] = R[m, |l-j|]
        P1 = (s[j] * A2[j])[:, None] - 2 * s[j][:, None] * RT.T        # [l,m]
        P2 = (s[j] * A2[j])[None, :] - 2 * s[j][None, :] * RT          # [l,m]: R[l,|m-j|] = RT[l,m]
        P3 = P3base - 2 * s * Rx[j][AD]
        co = 16 * (3 + 2 * (AD == (IDX[:, None] - j)) * (s[j][:, None] * s))
        e3 = E + lin[j] + base2 + 8 * (G[j][:, None] + G[j][None, :]) + 8 * (P1 + P2 + P3) + co
        e3 = np.where(UP & (IDX[:, None] > j), e3, 1e18)
        f = int(e3.argmin()); l, m = divmod(f, N)
        if e3[l, m] < bestE:
            bestE = e3[l, m]; bt = (j, l, m)
    return bestE, bt

def selftest():
    a = rng.choice(np.array([-1, 1]), N)
    for fn in (best12, best3):
        e, t = fn(a) if fn is best12 else fn(a, sample=[3, 50, 120])
        b = a.copy(); b[list(t)] *= -1
        assert energy(b) == int(round(e)), (fn.__name__, energy(b), e, t)
    # brute check of 3-flip optimality on sample j
    e, t = best3(a, sample=[170])
    bb = min(energy(np.where(np.isin(IDX, [170, l, m]), -a, a)) for l in range(171, N) for m in range(l + 1, N))
    assert bb == int(round(e)), (bb, e)
    a2 = a.copy()
    e, t = best12(a2)
    print('selftest ok')
selftest()

def descend(a, use3=True):
    a = a.copy(); E = energy(a)
    while True:
        e, t = best12(a)
        if e < E - 0.5:
            a[list(t)] *= -1; E = int(round(e)); record(a, E); continue
        if not use3 or time.process_time() - T0 > budget:
            return a, E, False
        e, t = best3(a)
        if e < E - 0.5:
            a[list(t)] *= -1; E = int(round(e)); record(a, E); continue
        return a, E, True

if mode == 'leg':
    seeds = legendre_seeds()
    print('top:', [(e, p, r) for e, p, r, _ in seeds[:12]])
    res = []
    for e, p, r, a in seeds[:nseed]:
        b, E, _ = descend(a, use3=False)
        res.append((E, e, p, r, b))
    res.sort(key=lambda t: t[0])
    print('after 1+2 flip:', [(E, e, p, r) for E, e, p, r, _ in res[:25]], 't %.1f' % (time.process_time() - T0), flush=True)
    seen = set(); out = []
    for E, e, p, r, b in res:
        key = b.tobytes()
        if key in seen or time.process_time() - T0 > budget:
            continue
        seen.add(key)
        t1 = time.process_time()
        b2, E2, full = descend(b, use3=True)
        out.append((E, E2, p, r, full))
        print('3flip:', E, '->', E2, p, r, full, 't %.1f' % (time.process_time() - T0), flush=True)
else:
    b2, E2, full = descend(gbest, use3=True)
    print('from best:', gE, E2, full)
print('final best E', gE, 'F %.4f' % (N * N / 2 / gE), 'cpu %.1f' % (time.process_time() - T0))
