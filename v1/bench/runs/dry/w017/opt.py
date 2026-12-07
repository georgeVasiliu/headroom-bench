import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np
from fractions import Fraction
from scipy.optimize import minimize

T0 = time.process_time()
D = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1]); seed = int(sys.argv[2]); MAXIT = int(sys.argv[3]) if len(sys.argv) > 3 else 150
MODE = sys.argv[4] if len(sys.argv) > 4 else "multi"
rng = np.random.default_rng(seed)
N = 28
I, J = np.triu_indices(N, 1)
NP = len(I)

def cons(z):
    x, y, r = z[:N], z[N:2*N], z[2*N:]
    cx = np.maximum(1 - x, 0); cy = np.maximum(1 - y, 0)
    dx = x[I] - x[J]; dy = y[I] - y[J]; s = r[I] + r[J]
    return np.concatenate([x - r, y - r, 2 - x - r, 1.6 - y - r, cx*cx + cy*cy - r*r, dx*dx + dy*dy - s*s])

E = np.eye(N)
JB = np.zeros((5*N + NP, 3*N))
JB[0:N, 0:N] = E; JB[0:N, 2*N:] = -E
JB[N:2*N, N:2*N] = E; JB[N:2*N, 2*N:] = -E
JB[2*N:3*N, 0:N] = -E; JB[2*N:3*N, 2*N:] = -E
JB[3*N:4*N, N:2*N] = -E; JB[3*N:4*N, 2*N:] = -E
K = np.arange(NP); R = np.arange(N)

def jac(z):
    x, y, r = z[:N], z[N:2*N], z[2*N:]
    Jm = JB.copy()
    cx = np.maximum(1 - x, 0); cy = np.maximum(1 - y, 0)
    Jm[4*N + R, R] = -2*cx; Jm[4*N + R, N + R] = -2*cy; Jm[4*N + R, 2*N + R] = -2*r
    dx = x[I] - x[J]; dy = y[I] - y[J]; s = r[I] + r[J]
    o = 5*N
    Jm[o + K, I] = 2*dx; Jm[o + K, J] = -2*dx
    Jm[o + K, N + I] = 2*dy; Jm[o + K, N + J] = -2*dy
    Jm[o + K, 2*N + I] = -2*s; Jm[o + K, 2*N + J] = -2*s
    return Jm

g0 = np.concatenate([np.zeros(2*N), -np.ones(N)])
def f(z): return -z[2*N:].sum()
def fj(z): return g0
bounds = [(0, 2)]*N + [(0, 1.6)]*N + [(1e-4, 1)]*N

def exact_ok(C):
    for (x, y, r) in C:
        if r <= 0 or x - r < 0 or y - r < 0 or x + r > 2 or y + r > Fraction(8, 5): return False
        dx = 1 - x if x < 1 else 0; dy = 1 - y if y < 1 else 0
        if dx*dx + dy*dy < r*r: return False
    for i in range(N):
        for j in range(i+1, N):
            if (C[i][0]-C[j][0])**2 + (C[i][1]-C[j][1])**2 < (C[i][2]+C[j][2])**2: return False
    return True

def read_best():
    try:
        return float(open(os.path.join(D, "best_score.txt")).read())
    except Exception:
        return 3.5

def save(z):
    x, y, r = z[:N], z[N:2*N], z[2*N:]
    for sh in (1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5):
        S = [("%.13f" % x[i], "%.13f" % y[i], "%.13f" % (r[i] - sh)) for i in range(N)]
        C = [tuple(Fraction(t) for t in s) for s in S]
        if exact_ok(C):
            sc = float(sum(c[2] for c in C))
            if sc > read_best():
                with open(os.path.join(D, "solution.txt"), "w") as fh:
                    fh.write("\n".join(" ".join(s) for s in S) + "\n")
                open(os.path.join(D, "best_score.txt"), "w").write(repr(sc))
                np.save(os.path.join(D, "best_z.npy"), z)
                print("saved", sc, "shrink", sh, flush=True)
            return sc
    return None

def inL(px, py, m):
    return (px >= m) & (py >= m) & (px <= 2 - m) & (py <= 1.6 - m) & ((py <= 1 - m) | (px <= 1 - m))

def init():
    while True:
        if rng.random() < 0.25:
            pts = []
            while len(pts) < N:
                p = rng.random(2) * [2, 1.6]
                if inL(p[0], p[1], 0.08): pts.append(p)
            P = np.array(pts); r0 = np.full(N, 0.03)
            return np.concatenate([P[:, 0], P[:, 1], r0])
        d = rng.uniform(0.26, 0.40)
        ox, oy = rng.random(2) * d
        pts = []
        h = d * np.sqrt(3) / 2 * rng.uniform(0.9, 1.1)
        for a in range(-2, 12):
            for b in range(-2, 12):
                px = ox + b*d + (a % 2)*d/2; py = oy + a*h
                pts.append((px, py))
        P = np.array(pts)
        if rng.random() < 0.5: P = P[:, ::-1].copy()
        P = P[inL(P[:, 0], P[:, 1], 0.3*d)]
        if len(P) < N: continue
        P = P[rng.permutation(len(P))[:N]]
        P = P + rng.normal(0, 0.01, P.shape)
        return np.concatenate([P[:, 0], P[:, 1], np.full(N, 0.3*d)])

def run(z0, maxit):
    res = minimize(f, z0, jac=fj, bounds=bounds, method="SLSQP",
                   constraints=[{"type": "ineq", "fun": cons, "jac": jac}],
                   options={"maxiter": maxit, "ftol": 1e-13})
    return res.x, res.nit

def el(): return time.process_time() - T0

if MODE == "polish":
    zb = np.load(os.path.join(D, "best_z.npy"))
    k = 0
    while el() < TL:
        if k == 0: z0 = zb.copy()
        else:
            z0 = zb.copy(); sig = rng.choice([0.005, 0.015, 0.04])
            z0[:2*N] += rng.normal(0, sig, 2*N); z0[2*N:] *= 0.9
            if rng.random() < 0.5:
                # relocate smallest circle to random spot
                i = np.argmin(zb[2*N:]) if rng.random() < 0.5 else rng.integers(N)
                while True:
                    p = rng.random(2) * [2, 1.6]
                    if inL(p[0], p[1], 0.05): break
                z0[i] = p[0]; z0[N+i] = p[1]; z0[2*N+i] = 0.01
        z, nit = run(z0, MAXIT)
        sc = save(z)
        print("polish", k, sc, nit, round(el(), 1), flush=True)
        if sc is not None and sc >= read_best() - 1e-12: zb = z
        k += 1
else:
    k = 0
    while el() < TL:
        z, nit = run(init(), MAXIT)
        sc = save(z)
        print(k, sc, nit, round(el(), 1), flush=True)
        k += 1
