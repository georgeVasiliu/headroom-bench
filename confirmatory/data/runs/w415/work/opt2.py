import numpy as np, time, sys, math
from lib import N, build_W

W = build_W()
Wc = np.asfortranarray(W.astype(np.float64))
diagW = np.diag(W).astype(np.float64)
diagW[0] = 0.0
COLS = [Wc[:, i] for i in range(N+1)]   # pre-sliced columns (contiguous copies)
COLS[0] = None

def energy(x):
    return int(round(float(x @ (Wc @ x))))

def descend(x, g):
    while True:
        delta = -4.0*x*g + 4.0*diagW
        i = int(np.argmin(delta))
        if delta[i] >= -1e-9: break
        x[i] = -x[i]
        g += 2.0*x[i]*COLS[i]
    return x, g

def greedy_from(x, rng):
    g = Wc @ x
    # randomized first-improvement pre-pass sometimes
    x, g = descend(x, g)
    return x, g

def ils(x, g, budget_end, rng, kmax=8, T=0.0, log=None):
    e = float(x@g)
    best_e = e; best_x = x.copy()
    cur_e = e
    fails = 0
    while time.time() < budget_end:
        k = int(rng.integers(2, kmax+1))
        y = x.copy()
        pos = rng.choice(N, size=k, replace=False)+1
        y[pos] = -y[pos]
        gy = Wc @ y
        y, gy = descend(y, gy)
        ey = float(y@gy)
        fails += 1
        if ey < cur_e - 1e-9 or (T>0 and rng.random() < math.exp(-(ey-cur_e)/T)):
            x, g, cur_e = y, gy, ey
            if ey < best_e - 1e-9:
                best_e = ey; best_x = y.copy(); fails = 0
                if log: print('  ils best', best_e, flush=True)
        if fails > 300:
            # restart from best
            x = best_x.copy(); g = Wc@x; cur_e = best_e; fails = 0
    return best_x, best_e

if __name__ == '__main__':
    tA = float(sys.argv[1]); tB = float(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv)>3 else 0
    rng = np.random.default_rng(seed)
    t0 = time.time()
    best = None
    it = 0
    while time.time()-t0 < tA:
        it += 1
        x = rng.integers(0,2,N+1).astype(np.float64)*2-1; x[0]=0
        x, g = greedy_from(x, rng)
        e = float(x@g)
        if best is None or e < best[0]:
            best = (e, x.copy()); print('restart best', e, 'it', it, 't', round(time.time()-t0,2), flush=True)
    print('phase A done', best[0], it, flush=True)
    x, g = best[1].copy(), Wc@best[1]
    x, e = ils(x, g, time.time()+tB, rng, kmax=6, T=0.0, log=True)
    print('phase B done', e, flush=True)
    if e < best[0]: best = (e, x)
    np.save('/work/best_x.npy', best[1])
    print('FINAL', best[0], 'score', 10**9//int(best[0]))
