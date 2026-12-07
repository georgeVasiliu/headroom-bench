import numpy as np, sys, time, os
from fractions import Fraction
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
N = 28
iu, ju = np.triu_indices(N, 1)
W, H = 2.0, 1.6


def pen(z, mu):
    x, y, r = z[:N], z[N:2 * N], z[2 * N:]
    dx = x[iu] - x[ju]; dy = y[iu] - y[ju]
    d = np.sqrt(dx * dx + dy * dy) + 1e-12
    v = np.maximum(0.0, r[iu] + r[ju] - d)
    f = -r.sum() + mu * (v * v).sum()
    c = 2 * mu * v
    gx = -np.bincount(iu, c * dx / d, N) + np.bincount(ju, c * dx / d, N)
    gy = -np.bincount(iu, c * dy / d, N) + np.bincount(ju, c * dy / d, N)
    gr = -1.0 + np.bincount(iu, c, N) + np.bincount(ju, c, N)
    w = np.maximum(0, r - x); f += mu * (w * w).sum(); gr += 2 * mu * w; gx -= 2 * mu * w
    w = np.maximum(0, r - y); f += mu * (w * w).sum(); gr += 2 * mu * w; gy -= 2 * mu * w
    w = np.maximum(0, x + r - W); f += mu * (w * w).sum(); gr += 2 * mu * w; gx += 2 * mu * w
    w = np.maximum(0, y + r - H); f += mu * (w * w).sum(); gr += 2 * mu * w; gy += 2 * mu * w
    ex = np.maximum(1 - x, 0); ey = np.maximum(1 - y, 0)
    dist = np.sqrt(ex * ex + ey * ey)
    ins = (x >= 1) & (y >= 1)
    ds = np.where(dist > 0, dist, 1.0)
    w = np.where(ins, 0.0, np.maximum(0, r - dist))
    f += mu * (w * w).sum(); gr += 2 * mu * w
    gx += 2 * mu * w * ex / ds; gy += 2 * mu * w * ey / ds
    if ins.any():
        px = x - 1; py = y - 1
        m = np.minimum(px, py)
        w = np.where(ins, r + m, 0.0)
        f += mu * (w * w).sum(); gr += 2 * mu * w
        gx += np.where(ins & (px <= py), 2 * mu * w, 0.0)
        gy += np.where(ins & (px > py), 2 * mu * w, 0.0)
    return f, np.concatenate([gx, gy, gr])


BND = [(0, W)] * N + [(0, H)] * N + [(0.005, 1.0)] * N


def penrun(z, mus=(3, 30, 300, 3000, 30000), it=250):
    for mu in mus:
        res = minimize(pen, z, args=(mu,), jac=True, method='L-BFGS-B', bounds=BND,
                       options={'maxiter': it, 'maxfun': it * 2})
        z = res.x
    return z


def polish(z, maxiter=150):
    x, y, r = z[:N], z[N:2 * N], z[2 * N:]
    d = np.hypot(x[iu] - x[ju], y[iu] - y[ju])
    sel = (d - r[iu] - r[ju]) < 0.12
    I = iu[sel]; J = ju[sel]; P = len(I)
    ar = np.arange(P); an = np.arange(N)

    def con(z):
        x, y, r = z[:N], z[N:2 * N], z[2 * N:]
        ex = np.maximum(1 - x, 0); ey = np.maximum(1 - y, 0)
        return np.concatenate([
            (x[I] - x[J]) ** 2 + (y[I] - y[J]) ** 2 - (r[I] + r[J]) ** 2,
            x - r, y - r, W - x - r, H - y - r,
            ex * ex + ey * ey - r * r])

    def jac(z):
        x, y, r = z[:N], z[N:2 * N], z[2 * N:]
        Jm = np.zeros((P + 5 * N, 3 * N))
        dx = x[I] - x[J]; dy = y[I] - y[J]; s = r[I] + r[J]
        Jm[ar, I] = 2 * dx; Jm[ar, J] = -2 * dx
        Jm[ar, N + I] = 2 * dy; Jm[ar, N + J] = -2 * dy
        Jm[ar, 2 * N + I] = -2 * s; Jm[ar, 2 * N + J] = -2 * s
        o = P
        Jm[o + an, an] = 1; Jm[o + an, 2 * N + an] = -1; o += N
        Jm[o + an, N + an] = 1; Jm[o + an, 2 * N + an] = -1; o += N
        Jm[o + an, an] = -1; Jm[o + an, 2 * N + an] = -1; o += N
        Jm[o + an, N + an] = -1; Jm[o + an, 2 * N + an] = -1; o += N
        ex = np.maximum(1 - x, 0); ey = np.maximum(1 - y, 0)
        Jm[o + an, an] = -2 * ex; Jm[o + an, N + an] = -2 * ey; Jm[o + an, 2 * N + an] = -2 * r
        return Jm

    g = np.zeros(3 * N); g[2 * N:] = -1
    res = minimize(lambda z: -z[2 * N:].sum(), z, jac=lambda z: g, method='SLSQP',
                   constraints=[{'type': 'ineq', 'fun': con, 'jac': jac}],
                   bounds=BND, options={'maxiter': maxiter, 'ftol': 1e-12})
    return res.x


def viol(z):
    x, y, r = z[:N], z[N:2 * N], z[2 * N:]
    d = np.hypot(x[iu] - x[ju], y[iu] - y[ju])
    v = max(0.0, (r[iu] + r[ju] - d).max())
    v = max(v, (r - x).max(), (r - y).max(), (x + r - W).max(), (y + r - H).max())
    ex = np.maximum(1 - x, 0); ey = np.maximum(1 - y, 0)
    v = max(v, (r - np.sqrt(ex * ex + ey * ey)).max())
    return v


def exact_ok(rows):
    C = [tuple(Fraction(s) for s in t) for t in rows]
    for x, y, r in C:
        if r <= 0 or x - r < 0 or y - r < 0 or x + r > 2 or y + r > Fraction(8, 5): return False
        dx = 1 - x if x < 1 else 0; dy = 1 - y if y < 1 else 0
        if dx * dx + dy * dy < r * r: return False
    for i in range(N):
        for j in range(i + 1, N):
            if (C[i][0] - C[j][0]) ** 2 + (C[i][1] - C[j][1]) ** 2 < (C[i][2] + C[j][2]) ** 2: return False
    return True


def file_score():
    try:
        return sum(float(l.split()[2]) for l in open(os.path.join(HERE, 'solution.txt')) if l.strip())
    except Exception:
        return 0.0


def save(z):
    v = viol(z)
    if v > 1e-6: return None
    x, y, r = z[:N], z[N:2 * N], z[2 * N:]
    delta = v + 1e-11
    for _ in range(8):
        rr = r - delta
        rows = [("%.14f" % x[i], "%.14f" % y[i], "%.14f" % rr[i]) for i in range(N)]
        if rr.min() > 0 and exact_ok(rows):
            sc = sum(float(t[2]) for t in rows)
            if sc > file_score():
                with open(os.path.join(HERE, 'solution.txt.tmp'), 'w') as f:
                    f.write("\n".join(" ".join(t) for t in rows) + "\n")
                os.replace(os.path.join(HERE, 'solution.txt.tmp'), os.path.join(HERE, 'solution.txt'))
                np.save(os.path.join(HERE, 'best.npy'), z)
            return sc
        delta *= 10
    return None


def inL(x, y):
    return not (x > 1 and y > 1)


def rand_start(rng):
    kind = rng.integers(3)
    pts = []
    if kind == 0:
        while len(pts) < N:
            a, b = rng.uniform(0.05, 1.95), rng.uniform(0.05, 1.55)
            if inL(a + 0.05, b + 0.05): pts.append((a, b))
        r = rng.uniform(0.03, 0.12, N)
    else:
        s = rng.uniform(0.27, 0.33); ox, oy = rng.uniform(0, s, 2)
        cand = []
        for k in range(-1, 9):
            for l in range(-1, 9):
                a = ox + s * l + (s / 2 if k % 2 else 0); b = oy + s * 0.866 * k
                if kind == 2: a, b = b, a
                if 0.05 < a < 1.95 and 0.05 < b < 1.55 and inL(a + 0.05, b + 0.05): cand.append((a, b))
        rng.shuffle(cand)
        pts = cand[:N]
        while len(pts) < N:
            a, b = rng.uniform(0.05, 1.95), rng.uniform(0.05, 1.55)
            if inL(a + 0.05, b + 0.05): pts.append((a, b))
        pts = [(a + rng.normal(0, 0.02), b + rng.normal(0, 0.02)) for a, b in pts]
        r = np.full(N, 0.08) * rng.uniform(0.7, 1.3, N)
    p = np.array(pts)
    return np.concatenate([p[:, 0], p[:, 1], r])


def perturb(z, rng):
    z = z.copy()
    x, y, r = z[:N], z[N:2 * N], z[2 * N:]
    k = rng.integers(4)
    if k == 0:
        s = rng.choice([0.01, 0.03, 0.06])
        x += rng.normal(0, s, N); y += rng.normal(0, s, N); r *= 0.8
    elif k == 1:
        m = rng.integers(1, 4)
        idx = np.argsort(r)[:m] if rng.random() < 0.5 else rng.choice(N, m, replace=False)
        for i in idx:
            while True:
                a, b = rng.uniform(0.05, 1.95), rng.uniform(0.05, 1.55)
                if inL(a + 0.05, b + 0.05): break
            x[i], y[i], r[i] = a, b, 0.02
        r *= 0.9
    elif k == 2:
        i = rng.integers(N)
        d = np.hypot(x - x[i], y - y[i])
        nb = d < 0.5
        x[nb] += rng.normal(0, 0.06, nb.sum()); y[nb] += rng.normal(0, 0.06, nb.sum()); r[nb] *= 0.6
    else:
        r[:] = r * rng.uniform(0.5, 1.1, N)
        x += rng.normal(0, 0.02, N); y += rng.normal(0, 0.02, N)
    return z


def main():
    mode = sys.argv[1]; T = float(sys.argv[2]); seed = int(sys.argv[3])
    rng = np.random.default_rng(seed)
    t0 = time.process_time()
    best = -1; bz = None; n = 0; npol = 0
    scores = []
    if mode == 'bh':
        bz = np.load(os.path.join(HERE, 'best.npy')); best = bz[2 * N:].sum()
    while time.process_time() - t0 < T:
        n += 1
        if mode == 'ms':
            z = penrun(rand_start(rng))
        else:
            z = penrun(perturb(bz, rng), mus=(30, 300, 3000, 30000))
        est = z[2 * N:].sum() - 28 * viol(z)
        scores.append(est)
        if est < best - (0.04 if mode == 'ms' else 0.003): continue
        if mode == 'bh' and best - 4e-4 < est < best - 2e-5: continue
        z = polish(z); npol += 1
        sc = save(z)
        if sc is not None and sc > best + 1e-9:
            best = sc; bz = z
            print("t=%.1f n=%d new best %.9f" % (time.process_time() - t0, n, sc), flush=True)
    print("starts", n, "polished", npol, "best", best)
    s = np.sort(scores)[::-1]
    print("est top", np.round(s[:8], 4), "median", round(float(np.median(s)), 4))
    if bz is not None:
        print("radii", np.round(np.sort(bz[2 * N:]), 4))
        o = np.argsort(bz[N:2 * N])
        for i in o: print("%.4f %.4f %.4f" % (bz[i], bz[N + i], bz[2 * N + i]))


main()
