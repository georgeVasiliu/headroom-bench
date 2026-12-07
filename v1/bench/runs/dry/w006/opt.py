import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np
from fractions import Fraction
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
SOL = os.path.join(HERE, "solution.txt")
N = 28
TL = float(sys.argv[1]) if len(sys.argv) > 1 else 20.0
SEED = int(sys.argv[2]) if len(sys.argv) > 2 else 0
MODE = sys.argv[3] if len(sys.argv) > 3 else "mix"
MAXIT = int(sys.argv[4]) if len(sys.argv) > 4 else 150
rng = np.random.default_rng(SEED)
T0 = time.process_time()
I, J = np.triu_indices(N, 1)
NP = len(I)
AR = np.arange(N)

def cons(v):
    x, y, r = v[:N], v[N:2*N], v[2*N:]
    dx = x[I]-x[J]; dy = y[I]-y[J]; s = r[I]+r[J]
    mx = np.maximum(1-x, 0); my = np.maximum(1-y, 0)
    return np.concatenate([dx*dx+dy*dy-s*s, x-r, y-r, 2-x-r, 1.6-y-r, mx*mx+my*my-r*r])

def jac(v):
    x, y, r = v[:N], v[N:2*N], v[2*N:]
    dx = x[I]-x[J]; dy = y[I]-y[J]; s = r[I]+r[J]
    A = np.zeros((NP+5*N, 3*N))
    k = np.arange(NP)
    A[k, I] = 2*dx; A[k, J] = -2*dx
    A[k, N+I] = 2*dy; A[k, N+J] = -2*dy
    A[k, 2*N+I] = -2*s; A[k, 2*N+J] = -2*s
    o = NP
    A[o+AR, AR] = 1; A[o+AR, 2*N+AR] = -1; o += N
    A[o+AR, N+AR] = 1; A[o+AR, 2*N+AR] = -1; o += N
    A[o+AR, AR] = -1; A[o+AR, 2*N+AR] = -1; o += N
    A[o+AR, N+AR] = -1; A[o+AR, 2*N+AR] = -1; o += N
    mx = np.maximum(1-x, 0); my = np.maximum(1-y, 0)
    A[o+AR, AR] = -2*mx; A[o+AR, N+AR] = -2*my; A[o+AR, 2*N+AR] = -2*r
    return A

G = np.concatenate([np.zeros(2*N), -np.ones(N)])
BND = [(0, 2)]*N + [(0, 1.6)]*N + [(0.005, 1)]*N

def polish(v, maxit=MAXIT):
    res = minimize(lambda v: -v[2*N:].sum(), v, jac=lambda v: G, method="SLSQP",
                   bounds=BND, constraints=[{"type": "ineq", "fun": cons, "jac": jac}],
                   options={"maxiter": maxit, "ftol": 1e-10})
    return res.x

def inL(x, y):
    return 0 <= x <= 2 and 0 <= y <= 1.6 and not (x > 1 and y > 1)

def rand_start():
    pts = []
    while len(pts) < N:
        best = None; bd = -1
        for _ in range(6):
            while True:
                x = rng.uniform(0.05, 1.95); y = rng.uniform(0.05, 1.55)
                if not (x > 0.95 and y > 0.95): break
            d = min([np.hypot(x-p[0], y-p[1]) for p in pts], default=9)
            if d > bd: bd = d; best = (x, y)
        pts.append(best)
    p = np.array(pts)
    return np.concatenate([p[:, 0], p[:, 1], np.full(N, 0.05)])

def hex_start():
    while True:
        d = rng.uniform(0.27, 0.36); ox = rng.uniform(0.05, 0.2); oy = rng.uniform(0.05, 0.2)
        horiz = rng.random() < 0.5
        pts = []
        for a in range(-1, 12):
            for b in range(-1, 12):
                u = ox + d*b + (d/2 if a % 2 else 0); w = oy + d*a*0.866
                x, y = (u, w) if horiz else (w, u)
                if 0.04 < x < 1.96 and 0.04 < y < 1.56 and not (x > 0.96 and y > 0.96):
                    pts.append((x, y))
        if len(pts) >= N:
            idx = rng.permutation(len(pts))[:N]
            p = np.array(pts)[idx] + rng.normal(0, 0.01, (N, 2))
            return np.concatenate([p[:, 0], p[:, 1], np.full(N, 0.05)])

def perturb(v):
    v = v.copy()
    k = rng.integers(1, 4)
    r = v[2*N:]
    mode = rng.random()
    if mode < 0.5:
        idx = np.argsort(r)[:k] if rng.random() < 0.6 else rng.choice(N, k, replace=False)
        for i in idx:
            while True:
                x = rng.uniform(0.05, 1.95); y = rng.uniform(0.05, 1.55)
                if not (x > 0.95 and y > 0.95): break
            v[i] = x; v[N+i] = y; v[2*N+i] = 0.02
        v[2*N:] *= 0.9
    else:
        v[:2*N] += rng.normal(0, 0.03, 2*N)
        v[2*N:] *= 0.7
    v[:N] = np.clip(v[:N], 0.03, 1.97); v[N:2*N] = np.clip(v[N:2*N], 0.03, 1.57)
    return v

def exact(lines):
    C = [tuple(Fraction(s) for s in ln.split()) for ln in lines]
    if len(C) != N: return None
    for x, y, r in C:
        if r <= 0 or x-r < 0 or y-r < 0 or x+r > 2 or y+r > Fraction(8, 5): return None
        dx = 1-x if x < 1 else 0; dy = 1-y if y < 1 else 0
        if dx*dx+dy*dy < r*r: return None
    for i in range(N):
        for j in range(i+1, N):
            if (C[i][0]-C[j][0])**2+(C[i][1]-C[j][1])**2 < (C[i][2]+C[j][2])**2: return None
    return float(sum(c[2] for c in C))

def load():
    with open(SOL) as f:
        lines = [l for l in f.read().splitlines() if l.strip()]
    sc = exact(lines)
    a = np.array([[float(t) for t in l.split()] for l in lines])
    return sc, np.concatenate([a[:, 0], a[:, 1], a[:, 2]])

def try_save(v, cur):
    for eps in (2e-10, 1e-9, 1e-8, 1e-7, 1e-6):
        if v[2*N:].sum() - N*eps <= cur: return cur
        lines = ["%.13f %.13f %.13f" % (v[i], v[N+i], v[2*N+i]-eps) for i in range(N)]
        sc = exact(lines)
        if sc is not None:
            if sc > cur:
                with open(SOL + ".tmp", "w") as f: f.write("\n".join(lines) + "\n")
                os.replace(SOL + ".tmp", SOL)
                print("saved %.9f t=%.1f" % (sc, time.process_time()-T0), flush=True)
                return sc
            return cur
    return cur

cur, bestv = load()
print("start score", cur, flush=True)
it = 0; scores = []
tmax = 0
while True:
    el = time.process_time()-T0
    if el + 1.5*tmax + 0.5 > TL: break
    t1 = time.process_time()
    if MODE == "hop" or (MODE == "mix" and el > 0.5*TL):
        v0 = perturb(bestv)
    else:
        v0 = hex_start() if rng.random() < 0.5 else rand_start()
    try:
        v = polish(v0)
    except Exception as e:
        print("err", e); continue
    tmax = max(tmax, time.process_time()-t1)
    s = v[2*N:].sum(); scores.append(s); it += 1
    new = try_save(v, cur)
    if new > cur: cur = new; bestv = v
print("iters", it, "tmax %.2f" % tmax, "best", cur, "top", sorted(scores)[-5:])
