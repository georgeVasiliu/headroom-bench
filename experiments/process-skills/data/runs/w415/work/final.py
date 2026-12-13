import numpy as np, time, sys, math
from lib import N, build_W
W = build_W(); Wc = np.asfortranarray(W.astype(np.float64))
diagW = np.diag(W).astype(np.float64); diagW[0]=0.0
COLS=[Wc[:,i].copy() for i in range(N+1)]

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

def write_sol(x,path='/work/solution.txt'):
    open(path,'w').write(''.join('+' if v>0 else '-' for v in x[1:])+'\n')

def perturb(x, rng, scale):
    y=x.copy()
    t=rng.integers(0,4)
    if t==0:
        k=int(rng.integers(2,8+scale)); y[rng.integers(1,N+1,size=k)]*=-1.0
    elif t==1:
        a=int(rng.integers(1,N)); L=int(rng.integers(2,10+2*scale)); b=min(N+1,a+L)
        y[a:b]*=-1.0
    elif t==2:
        q=int(rng.integers(2,5)); r=int(rng.integers(0,q)); a=int(rng.integers(1,N+1))
        b=min(N+1,a+int(rng.integers(4,20+3*scale)))
        pos=np.arange(a,b); pos=pos[(pos-r)%q==0]; y[pos]*=-1.0
    else:
        q=int(rng.integers(2,6)); r=int(rng.integers(0,q))
        pos=np.arange(1,N+1); pos=pos[(pos-r)%q==0]
        k=int(rng.integers(2,6+scale)); sel=rng.choice(pos,size=min(k,len(pos)),replace=False)
        y[sel]*=-1.0
    return y

def main(tlim, seed, bestE):
    rng=np.random.default_rng(seed); t0=time.time()
    x=load('/work/solution.txt'); g=Wc@x; x,g=descend(x,g)
    best_e=float(x@g); best_x=x.copy(); cur_e=best_e; cx=x.copy()
    fails=0; it=0; scale=0
    while time.time()-t0<tlim:
        it+=1
        y=perturb(cx,rng,scale)
        gy=Wc@y; y,gy=descend(y,gy); ey=float(y@gy)
        if ey<=cur_e+1e-9:
            cx,cur_e=y,ey; fails=0
            if ey<best_e-1e-9:
                best_e=ey; best_x=y.copy(); scale=0
                print('best',best_e,'it',it,'t',round(time.time()-t0,1),flush=True)
                if best_e<bestE: write_sol(best_x); bestE=best_e
        else:
            fails+=1
            if fails>120:
                cx=best_x.copy(); cur_e=best_e; fails=0; scale=min(scale+1,4)
        if it%3000==0:
            y=rng.integers(0,2,N+1).astype(np.float64)*2-1; y[0]=0
            gy=Wc@y; y,gy=descend(y,gy); ey=float(y@gy)
            if ey<best_e-1e-9:
                best_e=ey; best_x=y.copy(); cx=y.copy(); cur_e=ey
                print('restart best',best_e,'it',it,'t',round(time.time()-t0,1),flush=True)
                if best_e<bestE: write_sol(best_x); bestE=best_e
    print('END',seed,best_e,'iters',it)
    return best_e

if __name__=='__main__':
    tlim=float(sys.argv[1]); base=int(sys.argv[2])
    for sd in range(int(sys.argv[3]), int(sys.argv[4])):
        main(tlim/ (int(sys.argv[4])-int(sys.argv[3])), sd, base)
