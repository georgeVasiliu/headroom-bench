import numpy as np, time, sys, math, os
from lib import N, build_W

W = build_W()
Wc = np.asfortranarray(W.astype(np.float64))
diagW = np.diag(W).astype(np.float64)

def energy(x):
    return int(round(float(x @ (W @ x))))

def descend(x, g=None, perm=None):
    if g is None: g = Wc @ x
    idx = np.arange(1, N+1)
    while True:
        delta = -4.0*x*g + 4.0*diagW
        delta[0] = 0.0
        i = int(np.argmin(delta))
        if delta[i] >= -1e-9: break
        x[i] = -x[i]
        g += 2.0*x[i]*Wc[:, i]
    return x, g

def greedy_from(x):
    g = Wc @ x
    x, g = descend(x, g)
    return x

def sa(x, g, T0, T1, steps, rng):
    """randomized-order sequential Metropolis"""
    best_e = float(x @ g)
    best_x = x.copy()
    cur = best_e
    idx = np.arange(1, N+1)
    logT = math.log(T0); logT1 = math.log(T1)
    for s in range(steps):
        frac = s/steps
        T = math.exp(logT + (logT1-logT)*(frac))
        rng.shuffle(idx)
        for ii in range(N):
            i = idx[ii]
            d = -4.0*x[i]*g[i] + 4.0*diagW[i]
            if d < 0:
                x[i] = -x[i]; g += 2.0*x[i]*Wc[:, i]; cur += d
            else:
                if T > 1e-12 and rng.random() < math.exp(-d/T):
                    x[i] = -x[i]; g += 2.0*x[i]*Wc[:, i]; cur += d
        if cur < best_e - 1e-9:
            best_e = cur; best_x = x.copy()
    return best_x, best_e

if __name__ == '__main__':
    tlimit = float(sys.argv[1]) if len(sys.argv)>1 else 20.0
    seed = int(sys.argv[2]) if len(sys.argv)>2 else 0
    rng = np.random.default_rng(seed)
    t0 = time.time()
    best = None
    it = 0
    while time.time()-t0 < tlimit:
        it += 1
        x = rng.integers(0,2,N+1).astype(np.float64)*2-1; x[0]=0
        x = greedy_from(x)
        e = float(x@(Wc@x))
        if best is None or e < best[0]:
            best = (e, x.copy())
            print('greedy best', e, 'it', it, 't', round(time.time()-t0,2)); sys.stdout.flush()
    print('phase1 done', best[0], it)
    np.save('/work/best_x.npy', best[1])
