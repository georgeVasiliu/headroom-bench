import numpy as np, time, sys, math
from lib import N, build_W

W = build_W()
Wc = np.asfortranarray(W.astype(np.float64))
diagW = np.diag(W).astype(np.float64); diagW[0]=0.0
COLS = [Wc[:, i].copy() for i in range(N+1)]

def descend(x, g):
    while True:
        delta = -4.0*x*g + 4.0*diagW
        i = int(np.argmin(delta))
        if delta[i] >= -1e-9: break
        x[i] = -x[i]
        g += 2.0*x[i]*COLS[i]
    return x, g

def write_sol(x, path='/work/solution.txt'):
    s=''.join('+' if v>0 else '-' for v in x[1:])
    open(path,'w').write(s+'\n')

def main(tlim, seed, startfile=None):
    rng = np.random.default_rng(seed)
    t0=time.time()
    if startfile:
        s=open(startfile).read().replace('\n','').replace(' ','')
        x=np.array([0.0]+[1.0 if c=='+' else -1.0 for c in s])
    else:
        x = rng.integers(0,2,N+1).astype(np.float64)*2-1; x[0]=0
    g = Wc@x
    x,g = descend(x,g)
    e = float(x@g)
    best_x=x.copy(); best_e=e
    cur_x=x.copy(); cur_g=g.copy(); cur_e=e
    kmax=6; fails=0; it=0
    while time.time()-t0 < tlim:
        it+=1
        k = int(rng.integers(2, kmax+1))
        y = cur_x.copy()
        pos = rng.integers(1, N+1, size=k)
        y[pos] *= -1.0
        gy = Wc@y
        y,gy = descend(y,gy)
        ey = float(y@gy)
        if ey <= cur_e + 1e-9:
            cur_x,cur_g,cur_e = y,gy,ey
            if ey < best_e - 1e-9:
                best_x,best_e = y.copy(),ey
                fails=0; kmax=6
                write_sol(best_x)
                print('best',best_e,'it',it,'t',round(time.time()-t0,1),'score',10**9//int(best_e),flush=True)
        else:
            fails+=1
            if fails>200:
                cur_x,cur_g,cur_e = best_x.copy(), Wc@best_x, best_e
                fails=0
                kmax = min(14, kmax+1)
        if it % 4000 == 0:
            # reheat: occasional SA-ish random kick from best
            y = best_x.copy()
            pos = rng.integers(1,N+1,size=int(rng.integers(10,25)))
            y[pos]*=-1.0
            gy=Wc@y; y,gy=descend(y,gy); ey=float(y@gy)
            if ey < best_e-1e-9:
                best_x,best_e=y.copy(),ey; write_sol(best_x)
                print('reheat best',best_e,'it',it,'t',round(time.time()-t0,1),flush=True)
    print('DONE best',best_e,'score',10**9//int(best_e),'iters',it)
    np.save('/work/best_x.npy', best_x)

if __name__=='__main__':
    main(float(sys.argv[1]), int(sys.argv[2]), sys.argv[3] if len(sys.argv)>3 else None)
