import numpy as np, time, sys, os
from core import *

B, c = build()

def calcT(x):
    T = np.zeros(N)
    for d in range(1, N + 1):
        vals = np.cumsum(x[d - 1::d])
        T[d - 1::d] += np.cumsum(vals[::-1])[::-1]
    return T

def tabu(x0, iters, rng, tenure_lo, tenure_hi, stall_limit, bestE=None, bestx=None):
    x = x0.copy()
    T = calcT(x)
    E = float((x * T).sum())
    if bestE is None or E < bestE:
        bestE, bestx = E, x.copy()
    tabu_until = np.zeros(N, dtype=np.int64)
    last_imp = 0
    for it in range(iters):
        dlt = 4.0 * c - 4.0 * x * T
        d2 = np.where(tabu_until > it, np.inf, dlt)
        i = int(np.argmin(d2))
        if d2[i] == np.inf:
            i = int(np.argmin(dlt))
        xo = x[i]
        x[i] = -xo
        T -= 2.0 * xo * B[i]
        E += dlt[i]
        tabu_until[i] = it + rng.integers(tenure_lo, tenure_hi)
        if E < bestE - 1e-9:
            bestE = E; bestx = x.copy(); last_imp = it
        if it - last_imp > stall_limit:
            break
    return bestE, bestx

def save(x, E, path='/work/best_x.txt'):
    np.savetxt(path, x, fmt='%d')
    with open('/work/best_E.txt', 'w') as f:
        f.write('%d\n' % E)

if __name__ == '__main__':
    tl = float(sys.argv[1])
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    rng = np.random.default_rng(seed)
    xg = np.loadtxt('/work/greedy_x.txt')
    t0 = time.time()
    bE, bx = tabu(xg, 3000000, rng, 100, 200, 200000)
    print('tabu from greedy', bE, round(time.time() - t0, 2)); sys.stdout.flush()
    save(bx, int(bE))
    t_end = t0 + tl
    n_it = 0
    while time.time() < t_end:
        n_it += 1
        x = bx.copy()
        k = rng.integers(3, 40)
        if rng.random() < 0.5:
            idx = rng.choice(N, k, replace=False)
        else:
            st = rng.integers(0, N - k)
            idx = np.arange(st, st + k)
        x[idx] = -x[idx]
        e0 = float((x * calcT(x)).sum())
        e1, x1 = tabu(x, 300000, rng, 60, 160, 15000, bestE=bE, bestx=bx)
        if e1 < bE - 1e-9:
            bE, bx = e1, x1
            save(bx, int(bE))
            print('ILS', n_it, int(bE), round(time.time() - t0, 1)); sys.stdout.flush()
    print('FINAL', int(bE), energy_np(bx))
