import numpy as np, time, sys, os
from core import *

B, c = build()

def calcT(x):
    T = np.zeros(N)
    for d in range(1, N + 1):
        vals = np.cumsum(x[d - 1::d])
        T[d - 1::d] += np.cumsum(vals[::-1])[::-1]
    return T

def save(x, E, path='/work/best_x.txt'):
    np.savetxt(path, x, fmt='%d')
    with open('/work/best_E.txt', 'w') as f:
        f.write('%d\n' % E)

def load(path='/work/best_x.txt'):
    if os.path.exists(path):
        return np.loadtxt(path)
    return None

def sa_reheat(x, rng, time_limit, T0=300.0, T1=0.2, cycle=3000000, log=print):
    T = calcT(x)
    E = float((x * T).sum())
    bestE, bestx = E, x.copy()
    logr = np.log(T1 / T0)
    t_end = time.time() + time_limit
    cyc = 0
    while time.time() < t_end:
        cyc += 1
        it = 0
        while it < cycle:
            n = min(50000, cycle - it)
            temp = T0 * np.exp(logr * it / cycle)
            # batched: precompute deltas once per n iterations? deltas change every move.
            for _ in range(n):
                i = rng.integers(N)
                xi = x[i]
                dlt = 4.0 * c[i] - 4.0 * xi * T[i]
                if dlt <= 0.0 or rng.random() < np.exp(-dlt / temp):
                    x[i] = -xi
                    T -= 2.0 * xi * B[i]
                    E += dlt
                    if E < bestE:
                        bestE = E; bestx = x.copy(); save(bestx, int(bestE))
            it += n
            if time.time() > t_end:
                break
        # restart from best with perturbation
        x = bestx.copy()
        T = calcT(x); E = bestE
        k = rng.integers(5, 25)
        idx = rng.choice(N, k, replace=False)
        xo = x[idx].copy()
        x[idx] = -xo
        # recompute exactly
        T = calcT(x); E = float((x * T).sum())
        log('cycle %d best %d cur %d' % (cyc, bestE, E))
    return bestE, bestx

if __name__ == '__main__':
    tl = float(sys.argv[1]) if len(sys.argv) > 1 else 60.0
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    rng = np.random.default_rng(seed)
    x = load()
    if x is None:
        x = rng.integers(0, 2, N) * 2.0 - 1.0
    else:
        print('loaded', energy_np(x))
    t0 = time.time()
    bE, bx = sa_reheat(x, rng, tl)
    print('FINAL', bE, energy_np(bx), round(time.time() - t0, 1))
