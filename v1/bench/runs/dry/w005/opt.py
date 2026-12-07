import sys, os, time, math
import numpy as np
from fractions import Fraction
from scipy.optimize import minimize

D = os.path.dirname(os.path.abspath(__file__))
n = 28
STRAIN = len(sys.argv) > 6
REGION = sys.argv[1] == 'reg'
IU, JU = np.triu_indices(n, 1)
NP = len(IU)

def cons(z):
    x, y, r = z[:n], z[n:2*n], z[2*n:]
    dx = x[IU]-x[JU]; dy = y[IU]-y[JU]; s = r[IU]+r[JU]
    cx = np.maximum(1-x, 0); cy = np.maximum(1-y, 0)
    return np.concatenate([dx*dx+dy*dy-s*s, x-r, y-r, 2-x-r, 1.6-y-r, cx*cx+cy*cy-r*r])

def jac(z):
    x, y, r = z[:n], z[n:2*n], z[2*n:]
    dx = x[IU]-x[JU]; dy = y[IU]-y[JU]; s = r[IU]+r[JU]
    J = np.zeros((NP+5*n, 3*n))
    k = np.arange(NP)
    J[k, IU] = 2*dx; J[k, JU] = -2*dx
    J[k, n+IU] = 2*dy; J[k, n+JU] = -2*dy
    J[k, 2*n+IU] = -2*s; J[k, 2*n+JU] = -2*s
    a = np.arange(n)
    o = NP
    J[o+a, a] = 1; J[o+a, 2*n+a] = -1; o += n
    J[o+a, n+a] = 1; J[o+a, 2*n+a] = -1; o += n
    J[o+a, a] = -1; J[o+a, 2*n+a] = -1; o += n
    J[o+a, n+a] = -1; J[o+a, 2*n+a] = -1; o += n
    cx = np.maximum(1-x, 0); cy = np.maximum(1-y, 0)
    J[o+a, a] = -2*cx; J[o+a, n+a] = -2*cy; J[o+a, 2*n+a] = -2*r
    return J

G = np.concatenate([np.zeros(2*n), -np.ones(n)])
BND = [(0, 2)]*n + [(0, 1.6)]*n + [(0.005, 1)]*n

def solve(z0, maxiter=300):
    res = minimize(lambda z: -z[2*n:].sum(), z0, jac=lambda z: G, method='SLSQP',
                   bounds=BND, constraints=[{'type': 'ineq', 'fun': cons, 'jac': jac}],
                   options={'maxiter': maxiter, 'ftol': 1e-11})
    return res.x

def exact_ok(C):
    H = Fraction(8, 5)
    for (x, y, r) in C:
        if r <= 0 or x-r < 0 or y-r < 0 or x+r > 2 or y+r > H: return False
        dx = 1-x if x < 1 else 0; dy = 1-y if y < 1 else 0
        if dx*dx+dy*dy < r*r: return False
    for i in range(n):
        for j in range(i+1, n):
            if (C[i][0]-C[j][0])**2+(C[i][1]-C[j][1])**2 < (C[i][2]+C[j][2])**2: return False
    return True

def finalize(z):
    """return (score, text) of an exactly valid version, or None"""
    x, y, r = z[:n], z[n:2*n], z[2*n:]
    for d in (1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4):
        rr = r*(1-d) - d
        if rr.min() <= 0: continue
        S = [("%.14f" % x[i], "%.14f" % y[i], "%.14f" % rr[i]) for i in range(n)]
        C = [tuple(Fraction(t) for t in s) for s in S]
        if exact_ok(C):
            return float(sum(c[2] for c in C)), "\n".join(" ".join(s) for s in S)+"\n"
    return None

def best_score():
    try: return float(open(os.path.join(D, 'best_score.txt')).read())
    except Exception: return 3.5

def save(z, tag):
    f = finalize(z)
    if f is None: return None
    sc, txt = f
    if sc > best_score():
        open(os.path.join(D, 'solution.txt'), 'w').write(txt)
        open(os.path.join(D, 'best_score.txt'), 'w').write(repr(sc))
        np.save(os.path.join(D, 'best_z.npy'), z)
        print("NEW BEST %.9f (%s)" % (sc, tag), flush=True)
    return sc

def inL(px, py, m=0.0):
    return (px >= m) and (py >= m) and (px <= 2-m) and (py <= 1.6-m) and not (px > 1-m and py > 1-m)

def rand_start(rng):
    pts = []
    while len(pts) < n:
        px, py = rng.uniform(0, 2), rng.uniform(0, 1.6)
        if inL(px, py, 0.05): pts.append((px, py))
    p = np.array(pts)
    return np.concatenate([p[:, 0], p[:, 1], np.full(n, 0.03)])

def hex_start(rng):
    for _ in range(200):
        d = rng.uniform(0.27, 0.36)
        ox, oy = rng.uniform(0, d), rng.uniform(0, d)
        vert = rng.random() < 0.5
        st = math.exp(rng.uniform(-0.18, 0.18)) if STRAIN else 1.0
        pts = []
        for a in range(-2, 12):
            for b in range(-2, 12):
                u = ox + st*d*a + (st*d/2 if b % 2 else 0); v = oy + d*math.sqrt(3)/2*b/st
                px, py = (v, u) if vert else (u, v)
                if inL(px, py, 0.08): pts.append((px, py))
        if len(pts) >= n:
            idx = rng.permutation(len(pts))[:n]
            p = np.array(pts)[idx] + rng.normal(0, 0.01, (n, 2))
            return np.concatenate([p[:, 0], p[:, 1], np.full(n, 0.05)])
    return rand_start(rng)

def hop(zb, rng):
    z = zb.copy()
    x, y, r = z[:n], z[n:2*n], z[2*n:]
    mode = rng.integers(0, 5) if not REGION else 5
    if mode == 5:      # regional re-pack: scramble k neighbouring circles
        c = rng.integers(0, n); k = rng.integers(3, 8)
        idx = np.argsort((x-x[c])**2+(y-y[c])**2)[:k]
        if rng.random() < 0.5:
            x[idx] += rng.normal(0, 0.12, k); y[idx] += rng.normal(0, 0.12, k)
        else:
            p = rng.permutation(k); x[idx] = x[idx][p]; y[idx] = y[idx][p]
            x[idx] += rng.normal(0, 0.03, k); y[idx] += rng.normal(0, 0.03, k)
        r[idx] = 0.02; r *= 0.97
    elif mode >= 3:     # move one circle (biased small) into the largest hole
        i = np.argsort(r + rng.normal(0, 0.03, n))[0] if mode == 3 else rng.integers(0, n)
        P = np.column_stack([rng.uniform(0, 2, 400), rng.uniform(0, 1.6, 400)])
        P = P[~((P[:, 0] > 1) & (P[:, 1] > 1))]
        m = np.ones(n, bool); m[i] = False
        dd = np.sqrt((P[:, :1]-x[m][None, :])**2 + (P[:, 1:]-y[m][None, :])**2) - r[m][None, :]
        cxx = np.maximum(1-P[:, 0], 0); cyy = np.maximum(1-P[:, 1], 0)
        h = np.minimum.reduce([dd.min(1), P[:, 0], P[:, 1], 2-P[:, 0], 1.6-P[:, 1], np.sqrt(cxx**2+cyy**2)])
        k = np.argmax(h)
        x[i], y[i], r[i] = P[k, 0], P[k, 1], max(h[k]*0.9, 0.01)
        r *= 0.98
        x += rng.normal(0, 0.003, n); y += rng.normal(0, 0.003, n)
    elif mode == 0:     # relocate k smallest-ish circles
        k = rng.integers(1, 4)
        idx = np.argsort(r + rng.normal(0, 0.02, n))[:k]
        for i in idx:
            while True:
                px, py = rng.uniform(0, 2), rng.uniform(0, 1.6)
                if inL(px, py, 0.03): break
            x[i], y[i], r[i] = px, py, 0.01
        r *= 0.97
    elif mode == 1:    # jitter all
        s = rng.choice([0.01, 0.03, 0.06])
        x += rng.normal(0, s, n); y += rng.normal(0, s, n); r *= 0.8
    else:              # swap two circles of different size & jitter
        i, j = rng.choice(n, 2, replace=False)
        r[i], r[j] = r[j], r[i]; r *= 0.85
        x += rng.normal(0, 0.01, n); y += rng.normal(0, 0.01, n)
    np.clip(x, 0.02, 1.98, out=x); np.clip(y, 0.02, 1.58, out=y)
    for i in range(n):
        if x[i] > 0.98 and y[i] > 0.98:
            if x[i]-1 < y[i]-1: x[i] = 0.95
            else: y[i] = 0.95
    return z

def main():
    mode = sys.argv[1]; budget = float(sys.argv[2]); seed = int(sys.argv[3])
    rng = np.random.default_rng(seed)
    t0 = time.process_time()
    el = lambda: time.process_time()-t0
    if mode == 'multi':
        res = {'rand': [], 'hex': []}
        k = 0
        while el() < budget:
            kind = 'rand' if k % 2 == 0 else 'hex'; k += 1
            t1 = el()
            z = solve(rand_start(rng) if kind == 'rand' else hex_start(rng))
            sc = save(z, kind)
            r = z[2*n:]
            print("%s score=%s t=%.2f rmin=%.4f rmax=%.4f" % (kind, sc, el()-t1, r.min(), r.max()), flush=True)
            if sc: res[kind].append(sc)
        for kd in res:
            if res[kd]: print(kd, "n=%d mean=%.4f max=%.4f" % (len(res[kd]), np.mean(res[kd]), max(res[kd])))
    elif mode == 'hop':
        zb = np.load(os.path.join(D, 'best_z.npy')); sb = best_score()
        zc, scur = zb.copy(), sb
        it = acc = 0
        while el() < budget:
            it += 1
            z = solve(hop(zc, rng), maxiter=200)
            f = finalize(z)
            if f is None: continue
            sc = f[0]
            if sc > scur - 0.004 * rng.random():   # mild annealing acceptance
                zc, scur = z, sc; acc += 1
            if sc > sb + 1e-9:
                sb = sc; save(z, 'hop%d' % it)
        print("hops=%d accepted=%d best=%.9f t=%.1f" % (it, acc, sb, el()))
    elif mode == 'mix':
        thr = float(sys.argv[4]); nh = int(sys.argv[5])
        sb = best_score(); ns = nhop = imp = 0; scs = []
        while el() < budget:
            z = solve(hex_start(rng)); ns += 1
            f = finalize(z)
            if f is None: continue
            sc = f[0]; scs.append(sc); start_sc = sc
            if sc > sb: sb = sc; save(z, 'mixstart')
            if sc < sb - thr: continue
            fails = 0
            while fails < nh and el() < budget:
                z2 = solve(hop(z, rng), maxiter=200); nhop += 1
                f = finalize(z2)
                if f is not None and f[0] > sc + 1e-7:
                    z, sc = z2, f[0]; fails = 0
                    if sc > sb: sb = sc; save(z, 'mixhop')
                else: fails += 1
            imp += 1
            print("chain start=%.5f end=%.5f" % (start_sc, sc), flush=True)
        print("starts=%d hops=%d chains=%d startmean=%.4f startmax=%.4f best=%.9f" % (ns, nhop, imp, np.mean(scs), max(scs), sb))
    elif mode == 'reg':
        zb = np.load(os.path.join(D, 'best_z.npy')); sb = best_score(); it = eq = 0
        while el() < budget:
            it += 1
            z = solve(hop(zb, rng), maxiter=200)
            f = finalize(z)
            if f is None: continue
            if abs(f[0]-sb) < 1e-6: eq += 1
            if f[0] > sb + 1e-8:
                sb = f[0]; zb = z; save(z, 'reg%d' % it)
        print("reg hops=%d returned_to_same=%d best=%.9f" % (it, eq, sb))
    elif mode == 'info':
        z = np.load(os.path.join(D, 'best_z.npy'))
        o = np.argsort(-z[2*n:])
        for i in o: print("%.4f %.4f %.4f" % (z[i], z[n+i], z[2*n+i]))
        c = cons(z); print("active pairs", int((c[:NP] < 1e-7).sum()), "corner-active", int((c[-n:] < 1e-7).sum()))

main()
