import numpy as np, scipy.optimize as so, sys, time, json

N = 28
W = 2.0
H = 1.6
IU, JU = np.triu_indices(N, 1)
NCON = len(IU)


def evaluate(z, w):
    xs = z[0::3]; ys = z[1::3]; rs = z[2::3]
    F = -rs.sum()
    g = np.zeros((N, 3))
    g[:, 2] = -1.0
    tot = 0.0

    def add(vals, gx, gy, gr):
        # vals: (m,) ; gx,gy,gr arrays (m,) or scalars per row
        nonlocal tot
        v = np.minimum(vals, 0.0)
        nz = v < 0
        if nz.any():
            vv = v[nz]
            tot += 2.0 * w * (vv * vv).sum()
            c = 2.0 * w * vv * 2.0
            g[:, 0] += np.bincount(np.arange(N)[nz], weights=c * np.asarray(gx)[nz], minlength=N) if np.ndim(gx) else 0
            return c

    # simple constraints: use explicit vectorized form
    # x - r, y - r, W - x - r, H - y - r
    cons = [xs - rs, ys - rs, W - xs - rs, H - ys - rs]
    grads = [(1, 0, -1), (0, 1, -1), (-1, 0, -1), (0, -1, -1)]
    for cval, (a, b, c) in zip(cons, grads):
        v = np.minimum(cval, 0.0)
        nz = v < 0
        if nz.any():
            vv = v[nz]
            tot += 2.0 * w * (vv * vv).sum()
            cc = 4.0 * w * vv
            if a: g[nz, 0] += cc * a
            if b: g[nz, 1] += cc * b
            if c: g[nz, 2] += cc * c

    # corner
    dxc = np.maximum(1.0 - xs, 0.0)
    dyc = np.maximum(1.0 - ys, 0.0)
    cval = dxc * dxc + dyc * dyc - rs * rs
    v = np.minimum(cval, 0.0)
    nz = v < 0
    if nz.any():
        vv = v[nz]
        tot += 2.0 * w * (vv * vv).sum()
        cc = 4.0 * w * vv
        g[nz, 0] += cc * (-2.0 * dxc[nz])
        g[nz, 1] += cc * (-2.0 * dyc[nz])
        g[nz, 2] += cc * (-2.0 * rs[nz])

    # pairs
    dxi = xs[IU] - xs[JU]
    dyi = ys[IU] - ys[JU]
    rr = rs[IU] + rs[JU]
    cval = dxi * dxi + dyi * dyi - rr * rr
    v = np.minimum(cval, 0.0)
    nz = v < 0
    if nz.any():
        vv = v[nz]
        tot += 2.0 * w * (vv * vv).sum()
        cc = 4.0 * w * vv
        ii = IU[nz]; jj = JU[nz]
        ddx = 2.0 * dxi[nz] * cc
        ddy = 2.0 * dyi[nz] * cc
        ddr = -2.0 * rr[nz] * cc
        np.add.at(g, (ii, 0), ddx)
        np.add.at(g, (jj, 0), -ddx)
        np.add.at(g, (ii, 1), ddy)
        np.add.at(g, (jj, 1), -ddy)
        np.add.at(g, (ii, 2), ddr)
        np.add.at(g, (jj, 2), ddr)

    return F + tot, g.ravel()


def objective(w, iters):
    def f(z):
        F, g = evaluate(z, w)
        return F, g
    return f


bnds = []
for i in range(N):
    bnds += [(0.0, W), (0.0, H), (1e-9, 1.0)]


def optimize(z0, weights=(1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9), iters=3000):
    z = z0.copy()
    for w in weights:
        res = so.minimize(objective(w, iters), z, jac=True, method='L-BFGS-B',
                          bounds=bnds, options={'maxiter': iters, 'maxcor': 30,
                                                'ftol': 1e-16, 'gtol': 1e-14})
        z = res.x
    return z


def repair(z):
    """shrink radii so all constraints satisfied (Gauss-Seidel), returns feasible z"""
    z = z.copy()
    for sweep in range(60):
        xs = z[0::3]; ys = z[1::3]; rs = z[2::3]
        lim = np.minimum(np.minimum(xs, ys), np.minimum(W - xs, H - ys))
        dxc = np.maximum(1.0 - xs, 0.0)
        dyc = np.maximum(1.0 - ys, 0.0)
        lim = np.minimum(lim, np.sqrt(dxc * dxc + dyc * dyc))
        dxx = xs[:, None] - xs[None, :]
        dyy = ys[:, None] - ys[None, :]
        dd = np.sqrt(dxx * dxx + dyy * dyy)
        rr = rs[:, None] + rs[None, :]
        np.fill_diagonal(dd, 1e9)
        lim2 = np.min(dd - rs[None, :], axis=1)
        lim = np.minimum(lim, lim2)
        newr = np.minimum(rs, lim)
        if np.allclose(newr, rs):
            rs = newr
            break
        rs = newr
    z[2::3] = rs
    return z


def init_grid(rng, jitter=0.0):
    pts = []
    for j in range(4):
        for i in range(7):
            pts.append((0.142857 + 0.2857 * i, 0.125 + 0.25 * j))
    a = np.array(pts)
    a += rng.uniform(-jitter, jitter, a.shape)
    z = np.zeros(3 * N)
    z[0::3] = a[:, 0]; z[1::3] = a[:, 1]; z[2::3] = 0.125 * (1 + 0 * jitter)
    return z


def init_random(rng, r0=0.05):
    pts = []
    tries = 0
    while len(pts) < N and tries < 100000:
        tries += 1
        x = rng.uniform(0, W); y = rng.uniform(0, H)
        dxc = max(1 - x, 0); dyc = max(1 - y, 0)
        if dxc * dxc + dyc * dyc < r0 * r0:
            continue
        if x - r0 < 0 or y - r0 < 0 or x + r0 > W or y + r0 > H:
            continue
        ok = True
        for (px, py) in pts:
            if (px - x) ** 2 + (py - y) ** 2 < (2 * r0) ** 2:
                ok = False; break
        if ok:
            pts.append((x, y))
    while len(pts) < N:
        pts.append((rng.uniform(0, W), rng.uniform(0, H)))
    z = np.zeros(3 * N)
    z[0::3] = [p[0] for p in pts]; z[1::3] = [p[1] for p in pts]; z[2::3] = r0
    return z


def rand_inside(rng):
    z = np.zeros(3 * N)
    z[0::3] = rng.uniform(0, W, N)
    z[1::3] = rng.uniform(0, H, N)
    z[2::3] = 0.04
    return z


if __name__ == '__main__':
    budget = float(sys.argv[1]) if len(sys.argv) > 1 else 60.0
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    rng = np.random.default_rng(seed)
    t0 = time.time()
    best = -1
    bestz = None
    trial = 0
    while time.time() - t0 < budget:
        trial += 1
        k = trial % 3
        if k == 0:
            z0 = init_grid(rng, jitter=0.06)
        elif k == 1:
            z0 = init_random(rng, r0=0.06)
        else:
            z0 = rand_inside(rng)
        z = optimize(z0, iters=1500)
        zf = repair(z)
        s = zf[2::3].sum()
        if s > best:
            best = s; bestz = zf.copy()
            np.savetxt('/work/best.txt', bestz.reshape(N, 3), fmt='%.17g')
            print('trial', trial, 'seed', seed, 'score', s, 't', time.time() - t0, flush=True)
    print('FINAL', best)
