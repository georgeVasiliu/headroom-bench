import numpy as np, time, sys, math
from lib import N, build_W
W = build_W(); Wc = np.asfortranarray(W.astype(np.float64))
diagW = np.diag(W).astype(np.float64); diagW[0]=0.0
COLS = [Wc[:, i].copy() for i in range(N+1)]
def descend(x,g):
    while True:
        delta=-4.0*x*g+4.0*diagW
        i=int(np.argmin(delta))
        if delta[i]>=-1e-9: break
        x[i]=-x[i]; g+=2.0*x[i]*COLS[i]
    return x,g
def load(f):
    s=open(f).read().replace('\n','').replace(' ','')
    return np.array([0.0]+[1.0 if c=='+' else -1.0 for c in s])

def SA(x,g,T0,T1,end,rng):
    e=float(x@g); best_e=e; best_x=x.copy()
    t0=time.time(); idx=np.arange(1,N+1)
    logT0=math.log(T0); logT1=math.log(T1)
    while time.time()<end:
        frac=(time.time()-t0)/(end-t0)
        T=math.exp(logT0+(logT1-logT0)*frac)
        rng.shuffle(idx)
        for i in idx:
            d=-4.0*x[i]*g[i]+4.0*diagW[i]
            if d<0 or (d/T<40 and rng.random()<math.exp(-d/T)):
                x[i]=-x[i]; g+=2.0*x[i]*COLS[i]; e+=d
        if e<best_e-1e-9: best_e=e; best_x=x.copy()
    return best_x,best_e

def ILS(x,g,end,rng,kmin,kmax,Tacc):
    e=float(x@g); best_e=e; best_x=x.copy(); cur_e=e; cx=x.copy()
    fails=0; it=0
    while time.time()<end:
        it+=1
        k=int(rng.integers(kmin,kmax+1))
        y=cx.copy(); pos=rng.integers(1,N+1,size=k); y[pos]*=-1.0
        gy=Wc@y; y,gy=descend(y,gy); ey=float(y@gy)
        if ey<=cur_e+1e-9 or (Tacc>0 and rng.random()<math.exp(-(ey-cur_e)/Tacc)):
            cx,cur_e=y,ey
            if ey<best_e-1e-9: best_e=ey; best_x=y.copy(); fails=0
        else:
            fails+=1
            if fails>150: cx=best_x.copy(); cur_e=best_e; fails=0
    return best_x,best_e

if __name__=='__main__':
    mode=sys.argv[1]; tlim=float(sys.argv[2]); seed=int(sys.argv[3]); sf=sys.argv[4] if len(sys.argv)>4 else 'solution.txt'
    rng=np.random.default_rng(seed)
    x=load(sf); g=Wc@x; x,g=descend(x,g)
    print('start',float(x@g),flush=True)
    if mode=='sa':
        x2,e2=SA(x.copy(),g.copy(),float(sys.argv[5]),float(sys.argv[6]),time.time()+tlim,rng)
    elif mode=='ils':
        x2,e2=ILS(x.copy(),g.copy(),time.time()+tlim,rng,int(sys.argv[5]),int(sys.argv[6]),float(sys.argv[7]))
    print('END',mode,e2,flush=True)
    s=''.join('+' if v>0 else '-' for v in x2[1:])
    open('/work/cand_%s_%d_%s.txt'%(mode,seed,sys.argv[5] if len(sys.argv)>5 else ''),'w').write(s+'\n')
