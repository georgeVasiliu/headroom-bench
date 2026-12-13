import numpy as np, time, sys
sys.path.insert(0,'/work')
from core import N,W,Wd,E,init_g,flip,descent
def tabu(x0,iters,tenure,rng):
    x=x0.copy(); g=init_g(x); cur=E(x); best=cur; bx=x.copy()
    tu=np.zeros(N+1,dtype=np.int64)
    BIG=10**9
    for it in range(iters):
        delta=-4*x*g
        m=tu>it
        asp=m&(cur+delta<best)
        dd=np.where(m&~asp,BIG,delta)
        k=int(np.argmin(dd))
        if dd[k]>=BIG:
            tu[:]=0; dd=delta; k=int(np.argmin(dd))
        cur+=int(delta[k]); flip(x,g,k)
        tu[k]=it+tenure+int(rng.integers(0,tenure//2+1))
        if cur<best: best=cur; bx=x.copy()
    return bx,best
if __name__=='__main__':
    rng=np.random.default_rng(0)
    f=np.load('/work/best_mult2.npy')
    x,e=descent(f); print("descent from mult2:",e)
    t0=time.time()
    bx,b=tabu(x,20000,12,rng); print("tabu 20k:",b,"time",time.time()-t0)
    print("check",E(bx))
