import numpy as np, time, sys
from core import *
from ils import tabu, calcT, save, B, c

rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 7)
tl = float(sys.argv[1])
x = np.loadtxt('/work/best_x.txt')
T = calcT(x)
E = float((x * T).sum())
bestE, bestx = E, x.copy()
t_end = time.time() + tl
logr = np.log(0.4 / 40.0)
it = 0
ITERS = 400000
while time.time() < t_end:
    it += 1
    temp = 40.0 * np.exp(logr * (it % ITERS) / ITERS)
    if rng.random() < 0.25:
        L = int(rng.integers(2, 25))
        a = int(rng.integers(0, N - L))
        b = a + L
        xB = x[a:b]; TB = T[a:b]; BB = B[a:b, a:b]
        dlt = -4.0 * (xB * TB).sum() + 4.0 * (xB @ BB @ xB)
        if dlt <= 0 or rng.random() < np.exp(-dlt / temp):
            T -= 2.0 * (B[:, a:b] @ xB)
            x[a:b] = -xB
            E += dlt
    else:
        i = int(rng.integers(N))
        xi = x[i]
        dlt = 4.0 * c[i] - 4.0 * xi * T[i]
        if dlt <= 0 or rng.random() < np.exp(-dlt / temp):
            x[i] = -xi
            T -= 2.0 * xi * B[i]
            E += dlt
    if E < bestE - 1e-9:
        bestE = E; bestx = x.copy(); save(bestx, int(bestE))
        print('SA imp', int(bestE), flush=True)
    if it % ITERS == 0:
        x = bestx.copy(); T = calcT(x); E = bestE
print('phase1', int(bestE), flush=True)
# tabu polish
bE, bx = tabu(bestx, 2000000, rng, 60, 160, 40000, bestE=bestE, bestx=bestx)
if bE < bestE:
    bestE, bestx = bE, bx; save(bestx, int(bestE)); print('tabu imp', int(bestE), flush=True)
# ILS with block perturb
while time.time() < t_end:
    x = bestx.copy()
    k = int(rng.integers(5, 80))
    if rng.random() < 0.5:
        idx = rng.choice(N, k, replace=False)
    else:
        st = int(rng.integers(0, N - k)); idx = np.arange(st, st + k)
    x[idx] = -x[idx]
    e1, x1 = tabu(x, 200000, rng, 40, 140, 12000, bestE=bestE, bestx=bestx)
    if e1 < bestE - 1e-9:
        bestE, bestx = e1, x1; save(bestx, int(bestE))
        print('ILS imp', int(bestE), flush=True)
print('FINAL', int(bestE), energy_np(bestx))
