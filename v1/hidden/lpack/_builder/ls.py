# plain random-restart local search: random centres + small radii, then SLSQP
# maximizing sum of radii under the non-overlap / containment constraints.
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
from common import *
from scipy.optimize import minimize
seed = int(sys.argv[1]); T = float(sys.argv[2]) if len(sys.argv) > 2 else 240
rng = np.random.default_rng(seed); t0 = time.process_time()
I, J = np.triu_indices(N, 1)
def cons(z):
    x = z[:N]; y = z[N:2 * N]; r = z[2 * N:]
    pair = (x[I] - x[J]) ** 2 + (y[I] - y[J]) ** 2 - (r[I] + r[J]) ** 2
    dx = np.maximum(1 - x, 0); dy = np.maximum(1 - y, 0)
    return np.concatenate([pair, x - r, y - r, W - x - r, H - y - r, dx * dx + dy * dy - r * r])
P = len(I); idx = np.arange(N)
def jac(z):
    x = z[:N]; y = z[N:2 * N]; r = z[2 * N:]
    Jm = np.zeros((P + 5 * N, 3 * N))
    k = np.arange(P)
    Jm[k, I] = 2 * (x[I] - x[J]); Jm[k, J] = -2 * (x[I] - x[J])
    Jm[k, N + I] = 2 * (y[I] - y[J]); Jm[k, N + J] = -2 * (y[I] - y[J])
    Jm[k, 2 * N + I] = -2 * (r[I] + r[J]); Jm[k, 2 * N + J] = -2 * (r[I] + r[J])
    o = P
    Jm[o + idx, idx] = 1; Jm[o + idx, 2 * N + idx] = -1; o += N
    Jm[o + idx, N + idx] = 1; Jm[o + idx, 2 * N + idx] = -1; o += N
    Jm[o + idx, idx] = -1; Jm[o + idx, 2 * N + idx] = -1; o += N
    Jm[o + idx, N + idx] = -1; Jm[o + idx, 2 * N + idx] = -1; o += N
    dx = np.maximum(1 - x, 0); dy = np.maximum(1 - y, 0)
    Jm[o + idx, idx] = -2 * dx; Jm[o + idx, N + idx] = -2 * dy; Jm[o + idx, 2 * N + idx] = -2 * r
    return Jm
g0 = np.concatenate([np.zeros(2 * N), -np.ones(N)])
def rand_point():
    while True:
        x = rng.uniform(0, W); y = rng.uniform(0, H)
        if not (x > 1 and y > 1): return x, y
best = None; bs = 0; rep30 = None; nr = 0
while time.process_time() - t0 < T:
    pts = [rand_point() for _ in range(N)]
    z0 = np.array([p[0] for p in pts] + [p[1] for p in pts] + [0.02] * N)
    res = minimize(lambda z: -z[2 * N:].sum(), z0, jac=lambda z: g0, method='SLSQP',
                   constraints=[{'type': 'ineq', 'fun': cons, 'jac': jac}],
                   bounds=[(0, W)] * N + [(0, H)] * N + [(1e-4, 1.0)] * N,
                   options={'maxiter': 400, 'ftol': 1e-11})
    nr += 1
    z = res.x; X = list(zip(z[:N], z[N:2 * N], z[2 * N:]))
    s = z[2 * N:].sum()
    if s > bs:
        C = safe_strings(X)
        if C is not None:
            s2 = sum(float(c[2]) for c in C)
            if s2 > bs: bs = s2; best = C
    if rep30 is None and time.process_time() - t0 >= 30:
        rep30 = bs; print("seed", seed, "t=30 %.6f" % bs, flush=True)
print("seed", seed, "t=%g %.6f restarts %d" % (T, bs, nr), flush=True)
write(best, os.path.join(os.path.dirname(__file__), 'ls_seed%d.txt' % seed))
