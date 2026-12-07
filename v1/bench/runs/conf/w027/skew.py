import sys, time, os
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1]); seed = int(sys.argv[2]); M = int(sys.argv[3])
STALL = int(sys.argv[4]); PERT = int(sys.argv[5]); PAT = int(sys.argv[6])
rng = np.random.default_rng(seed)
t0 = time.process_time()
n = (M - 1) // 2
I = np.arange(n + 1); J = n - I; J2 = n + I
idx = np.arange(M)
POOL = os.path.join(D, 'pool_%d_%d.txt' % (M, seed))

def energy(a):
    c = np.correlate(a, a, 'full')[M:]
    return float(c @ c)

def build(a):
    T = np.zeros((M, M))
    for k in range(1, M):
        T[k:, k] += a[:M - k]
        T[:M - k, k] += a[k:]
    C = np.zeros(M)
    C[1:] = np.correlate(a, a, 'full')[M:]
    return T, C

def flip(a, T, C, m):
    C -= 2.0 * a[m] * T[m]
    a[m] = -a[m]
    ks = np.abs(idx - m)
    T[idx, ks] += 2.0 * a[m]
    T[m, 0] = 0.0

def tabu(a):
    a = a.copy()
    T, C = build(a)
    E = float(C @ C)
    bE = E; ba = a.copy()
    tu = np.zeros(n + 1, dtype=np.int64)
    it = 0; last = 0
    while it - last < STALL:
        it += 1
        AT = a[:, None] * T
        V = AT[J] + AT[J2]
        V[I[1:], 2 * I[1:]] -= 2.0 * a[J[1:]] * a[J2[1:]]
        V[0] = AT[n]
        d = -4.0 * (V @ C) + 4.0 * np.einsum('ij,ij->i', V, V)
        dd = np.where((tu < it) | (E + d < bE), d, np.inf)
        mn = dd.min()
        cand = np.flatnonzero(dd == mn)
        i = cand[0] if len(cand) == 1 else cand[rng.integers(len(cand))]
        flip(a, T, C, n - i)
        if i > 0:
            flip(a, T, C, n + i)
        E += mn
        tu[i] = it + rng.integers(4, 16)
        if E < bE:
            bE = E; ba = a.copy(); last = it
        if (it & 255) == 0 and time.process_time() - t0 > TL:
            break
    assert abs(energy(ba) - bE) < 1e-6
    return ba, bE, it

def rand_skew():
    a = np.ones(M)
    a[:n + 1] = rng.choice([-1.0, 1.0], n + 1)
    for i in range(1, n + 1):
        a[n + i] = a[n - i] * (1.0 if i % 2 == 0 else -1.0)
    return a

tot = 0; ibest = np.inf; ends = []
while time.process_time() - t0 < TL:
    cur, curE, it = tabu(rand_skew()); tot += it
    fail = 0
    while fail < PAT and time.process_time() - t0 < TL:
        a = cur.copy()
        for i in rng.choice(n + 1, PERT, replace=False):
            a[n - i] = -a[n - i]
            if i > 0:
                a[n + i] = -a[n + i]
        ba, bE, it = tabu(a); tot += it
        if bE < curE:
            cur, curE = ba, bE; fail = 0
        else:
            if bE == curE: cur = ba
            fail += 1
    ends.append(curE)
    with open(POOL, 'a') as f:
        f.write('%d %s\n' % (curE, ''.join('+' if x > 0 else '-' for x in cur)))
    ibest = min(ibest, curE)
    print('chain end', curE, 'F', M * M / 2 / curE, 'ibest', ibest, 'its', tot, 't', time.process_time() - t0, flush=True)
print('done', sorted(ends))
