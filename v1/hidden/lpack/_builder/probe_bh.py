# Builder-only headroom probe (NOT the plain local search): basin hopping.
# Start from a file, jitter centres, shrink radii, re-run SLSQP, accept if better.
# usage: probe_bh.py seed seconds start_file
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
def solve(z0):
    res = minimize(lambda z: -z[2 * N:].sum(), z0, jac=lambda z: g0, method='SLSQP',
                   constraints=[{'type': 'ineq', 'fun': cons, 'jac': jac}],
                   bounds=[(0, W)] * N + [(0, H)] * N + [(1e-4, 1.0)] * N,
                   options={'maxiter': 400, 'ftol': 1e-11})
    return res.x
A = np.loadtxt(sys.argv[3]); z = np.concatenate([A[:, 0], A[:, 1], A[:, 2]])
bs = A[:, 2].sum(); best = None; start = bs
while time.process_time() - t0 < T:
    z2 = z.copy()
    k = rng.integers(1, 6); ids = rng.choice(N, k, replace=False)
    z2[:2 * N] += rng.normal(0, 0.01, 2 * N)
    for i in ids:
        z2[i], z2[N + i] = rand_point()
    z2[2 * N:] = 0.5 * z2[2 * N:]; z2[2 * N + ids] = 0.01
    z2[:N] = np.clip(z2[:N], 0.01, W - 0.01); z2[N:2 * N] = np.clip(z2[N:2 * N], 0.01, H - 0.01)
    zn = solve(z2)
    C = safe_strings(list(zip(zn[:N], zn[N:2 * N], zn[2 * N:])))
    if C is None: continue
    s2 = sum(float(c[2]) for c in C)
    if s2 > bs: bs = s2; best = C; z = zn
print("probe BH seed", seed, "T", T, "start %.6f -> %.6f" % (start, bs))
if best: write(best, os.path.join(os.path.dirname(__file__), 'probe_seed%d.txt' % seed))
