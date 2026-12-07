import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np
from fractions import Fraction
from scipy.optimize import minimize

D = os.path.dirname(os.path.abspath(__file__))
N = 28
TL = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 0
MODE = sys.argv[3] if len(sys.argv) > 3 else "rand"
rng = np.random.default_rng(SEED)
I, J = np.triu_indices(N, 1)
M = len(I)
t0 = time.process_time()


def cons(v):
    x, y, r = v[:N], v[N:2 * N], v[2 * N:]
    pair = (x[I] - x[J]) ** 2 + (y[I] - y[J]) ** 2 - (r[I] + r[J]) ** 2
    dx = np.maximum(1 - x, 0)
    dy = np.maximum(1 - y, 0)
    return np.concatenate([pair, x - r, y - r, 2 - x - r, 1.6 - y - r, dx * dx + dy * dy - r * r])


def jac(v):
    x, y, r = v[:N], v[N:2 * N], v[2 * N:]
    Jm = np.zeros((M + 5 * N, 3 * N))
    k = np.arange(M)
    ddx = 2 * (x[I] - x[J]); ddy = 2 * (y[I] - y[J]); s = -2 * (r[I] + r[J])
    Jm[k, I] = ddx; Jm[k, J] = -ddx
    Jm[k, N + I] = ddy; Jm[k, N + J] = -ddy
    Jm[k, 2 * N + I] = s; Jm[k, 2 * N + J] = s
    a = np.arange(N)
    b = M
    Jm[b + a, a] = 1; Jm[b + a, 2 * N + a] = -1; b += N
    Jm[b + a, N + a] = 1; Jm[b + a, 2 * N + a] = -1; b += N
    Jm[b + a, a] = -1; Jm[b + a, 2 * N + a] = -1; b += N
    Jm[b + a, N + a] = -1; Jm[b + a, 2 * N + a] = -1; b += N
    dx = np.maximum(1 - x, 0); dy = np.maximum(1 - y, 0)
    Jm[b + a, a] = -2 * dx; Jm[b + a, N + a] = -2 * dy; Jm[b + a, 2 * N + a] = -2 * r
    return Jm


g = np.concatenate([np.zeros(2 * N), -np.ones(N)])
bounds = [(0, 2)] * N + [(0, 1.6)] * N + [(0.005, 1)] * N


def solve(v0, it=200):
    res = minimize(lambda v: -v[2 * N:].sum(), v0, jac=lambda v: g, method="SLSQP",
                   constraints=[{"type": "ineq", "fun": cons, "jac": jac}], bounds=bounds,
                   options={"maxiter": it, "ftol": 1e-12})
    return res.x


def exact_ok(rows):
    C = [tuple(Fraction(s) for s in t) for t in rows]
    for x, y, r in C:
        if r <= 0 or x - r < 0 or y - r < 0 or x + r > 2 or y + r > Fraction(8, 5):
            return False
        dx = 1 - x if x < 1 else 0
        dy = 1 - y if y < 1 else 0
        if dx * dx + dy * dy < r * r:
            return False
    for i in range(N):
        for j in range(i + 1, N):
            if (C[i][0] - C[j][0]) ** 2 + (C[i][1] - C[j][1]) ** 2 < (C[i][2] + C[j][2]) ** 2:
                return False
    return True


def finalize(v):
    x, y, r = v[:N].copy(), v[N:2 * N].copy(), v[2 * N:].copy()
    for eps in (2e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3):
        rr = r - eps
        if rr.min() <= 0:
            return None
        rows = [("%.15f" % x[i], "%.15f" % y[i], "%.15f" % rr[i]) for i in range(N)]
        if exact_ok(rows):
            return rows, float(sum(Fraction(t[2]) for t in rows))
    return None


def load_best():
    p = os.path.join(D, "best_score.txt")
    return float(open(p).read()) if os.path.exists(p) else 3.5


def save(v):
    f = finalize(v)
    if f is None:
        return None
    rows, sc = f
    if sc > load_best():
        with open(os.path.join(D, "solution.txt"), "w") as fh:
            fh.write("\n".join(" ".join(t) for t in rows) + "\n")
        open(os.path.join(D, "best_score.txt"), "w").write(repr(sc))
        np.save(os.path.join(D, "best.npy"), v)
        print("NEW BEST", sc, flush=True)
    return sc


def rand_start():
    pts = []
    d = rng.uniform(0.2, 0.3)
    tries = 0
    while len(pts) < N:
        tries += 1
        if tries > 3000:
            d *= 0.95; tries = 0
        px, py = rng.uniform(0.05, 1.95), rng.uniform(0.05, 1.55)
        if px > 0.95 and py > 0.95:
            continue
        if all((px - q[0]) ** 2 + (py - q[1]) ** 2 > d * d for q in pts):
            pts.append((px, py))
    p = np.array(pts)
    return np.concatenate([p[:, 0], p[:, 1], np.full(N, d * 0.4)])


scores = []
bestv = None
if MODE == "pert" and os.path.exists(os.path.join(D, "best.npy")):
    bestv = np.load(os.path.join(D, "best.npy"))
while time.process_time() - t0 < TL:
    if MODE == "pert" and bestv is not None:
        v0 = bestv.copy()
        sig = rng.choice([0.01, 0.03, 0.06])
        v0[:2 * N] += rng.normal(0, sig, 2 * N)
        if rng.random() < 0.5:  # relocate smallest circle to random spot
            k = np.argmin(v0[2 * N:])
            v0[k] = rng.uniform(0.1, 1.9); v0[N + k] = rng.uniform(0.1, 0.9); v0[2 * N + k] = 0.02
        v0[2 * N:] *= 0.9
    else:
        v0 = rand_start()
    try:
        v = solve(v0)
    except Exception as e:
        print("ERR", e); continue
    sc = save(v)
    if sc is not None:
        scores.append(sc)
        if MODE == "pert" and sc >= load_best() - 1e-12:
            bestv = v
print("runs", len(scores), "top", sorted(scores)[-5:], "cpu", time.process_time() - t0)
