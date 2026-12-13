import numpy as np, time, random, math, sys
N=650
A=np.load('A.npy')
Adiag=(4*np.diag(A)).astype(np.int64)
cols=[np.ascontiguousarray(A[:,p]) for p in range(N)]
Aint=A.astype(np.int64)
def E_of(x): return int(x@Aint@x)
def descend(x,g):
    while True:
        d=-4*x*g+Adiag
        p=int(np.argmin(d))
        if d[p]>=0: return x,g
        xp=x[p]; x[p]=-xp; g-=2*xp*cols[p]
def sa(x0,T0,T1,sweeps,deadline,bestE,bestx,log):
    x=x0.copy(); g=Aint@x
    T=T0
    n=0
    while time.time()<deadline:
        for _ in range(sweeps):
            p=random.randrange(N)
            dl=-4*x[p]*g[p]+Adiag[p]
            if dl<=0 or random.random()<math.exp(-dl/T):
                xp=x[p]; x[p]=-xp; g-=2*xp*cols[p]
            n+=1
        T=max(T1,T*0.97)
        e=int(x@g)
        if e<bestE:
            bestE=e; bestx=x.copy()
            open('best.txt','w').write(''.join('+' if v>0 else '-' for v in x))
            log.append((time.time(),e))
            print('new best',e,flush=True)
        if T<=T1:
            x,g=descend(x,g)
            e=int(x@g)
            if e<bestE:
                bestE=e; bestx=x.copy()
                open('best.txt','w').write(''.join('+' if v>0 else '-' for v in x))
                print('new best(desc)',e,flush=True)
            return bestE,bestx,n,True
    return bestE,bestx,n,False
random.seed(int(sys.argv[1]) if len(sys.argv)>1 else 0)
x=np.load('x_desc.npy')
bestE=int(x@Aint@x); bestx=x.copy()
t0=time.time()
budget=float(sys.argv[2]) if len(sys.argv)>2 else 30
log=[]
while time.time()-t0<budget:
    if random.random()<0.5:
        st=bestx.copy()
    else:
        st=np.array([random.choice([1,-1]) for _ in range(N)],dtype=np.int64)
    T0=random.choice([200,400,800,1500])
    bestE,bestx,n,done=sa(st,T0,2,2000,t0+budget,bestE,bestx,log)
print('final',bestE,'evals',n,'time',time.time()-t0)
np.save('best_x.npy',bestx)
