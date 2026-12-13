import numpy as np, time, sys, os
from core import *

B, c = build()

def calcT(x):
    T = np.zeros(N)
    for d in range(1, N + 1):
        vals = np.cumsum(x[d - 1::d])
        T[d - 1::d] += np.cumsum(vals[::-1])[::-1]
    return T

def tabu(x0, iters, rng, tenure_lo=8, tenure_hi=20, stall_limit=3000):
    x = x0.copy()
    T = calcT(x)
    E = float((x * T).sum())
    bestE, bestx = E, x.copy()
    tabu_until = np.zeros(N, dtype=np.int64)
    last_imp = 0
    for it in range(iters):
        dlt = 4.0 * c - 4.0 * x * T
        mask = tabu_until > it
        if mask.any():
            d2 = np.where(mask, np.inf, dlt)
            i = int(np.argmin(d2))
            if dlt[i] > 0 and E + dlt[i] < bestE:  # aspiration
                pass
            else:
                i = int(np.argmin(d2))
        else:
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

if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    iters = int(sys.argv[2]) if len(sys.argv) > 2 else 300000
    rng = np.random.default_rng(seed)
    x0 = rng.integers(0, 2, N) * 2.0 - 1.0
    t0 = time.time()
    Eb, xb = tabu(x0, iters, rng)
    print('tabu', Eb, round(time.time() - t0, 2), 'check', energy_np(xb))
