import numpy as np, time, sys
from core import *

B, c = build()
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)

def calcT(x):
    T = np.zeros(N)
    for d in range(1, N + 1):
        vals = np.cumsum(x[d - 1::d])
        suf = np.cumsum(vals[::-1])[::-1]
        T[d - 1::d] += suf
    return T

def Eof(x):
    return float((x * calcT(x)).sum())

def anneal(x0, iters, T0, T1, greedy_every=0):
    x = x0.copy()
    T = calcT(x)
    E = float((x * T).sum())
    bestE, bestx = E, x.copy()
    logr = np.log(T1 / T0)
    rnd = rng.random
    ci = c; Bi = B
    for it in range(iters):
        temp = T0 * np.exp(logr * it / iters)
        i = rng.integers(N)
        xi = x[i]
        dlt = 4.0 * ci[i] - 4.0 * xi * T[i]
        if dlt <= 0.0 or rnd() < np.exp(-dlt / temp):
            x[i] = -xi
            T -= 2.0 * xi * Bi[i]
            E += dlt
            if E < bestE:
                bestE = E; bestx = x.copy()
    return bestE, bestx

def greedy(x0):
    x = x0.copy()
    T = calcT(x)
    E = float((x * T).sum())
    improved = True
    while improved:
        improved = False
        dlt = 4.0 * c - 4.0 * x * T
        i = int(np.argmin(dlt))
        if dlt[i] < -1e-9:
            xo = x[i]
            x[i] = -xo
            T -= 2.0 * xo * B[i]
            E += dlt[i]
            improved = True
    return E, x

if __name__ == '__main__':
    x0 = rng.integers(0, 2, N) * 2.0 - 1.0
    print('start', Eof(x0), 'np', energy_np(x0))
    t0 = time.time()
    Eb, xb = anneal(x0, 200000, 200.0, 0.5)
    print('sa', Eb, time.time() - t0, 'check', energy_np(xb))
    Eg, xg = greedy(xb)
    print('greedy', Eg, 'check', energy_np(xg), time.time() - t0)
    np.savetxt('/work/best_x.txt', xg, fmt='%d')
