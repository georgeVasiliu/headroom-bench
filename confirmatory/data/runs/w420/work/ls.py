import numpy as np, sys, time, os
N=650
A=np.load('A.npy')
diag=np.diag(A).copy()
def energy_np(x):
    tot=0
    for d in range(1,N+1):
        cs=np.cumsum(x[d-1::d]); tot+=int(np.sum(cs*cs))
    return tot

def descent(x):
    y=A@x
    E=int(x@y)
    while True:
        delta=-4*x*y+4*diag
        i=int(np.argmin(delta))
        d0=int(delta[i])
        if d0>=0: break
        x[i]=-x[i]
        y+=2*x[i]*A[:,i]
        E+=d0
    return x,E

def ILS(x0, iters, seed, tlimit=None):
    rng=np.random.default_rng(seed)
    x=x0.copy()
    x,E=descent(x)
    best=(E,x.copy())
    t0=time.time()
    for it in range(iters):
        if tlimit and time.time()-t0>tlimit: break
        # perturb
        k=rng.integers(2,12)
        idx=rng.choice(N,k,replace=False)
        x[idx]*=-1
        x,E=descent(x)
        if E<best[0]:
            best=(E,x.copy())
            print("iter",it,"E",E,flush=True)
    return best

if __name__=='__main__':
    rng=np.random.default_rng(0)
    # TM seed
    tm=np.array([1 if bin(i).count('1')%2==0 else -1 for i in range(N)],dtype=np.int64)
    t0=time.time()
    x,E=descent(tm.copy())
    print("TM descent",E,"time",time.time()-t0)
    t0=time.time()
    x2,E2=descent(rng.choice(np.array([-1,1],dtype=np.int64),N))
    print("rand descent",E2,"time",time.time()-t0)

def ILS2(iters, seed, tlimit, kmin=2,kmax=12, verbose=True):
    rng=np.random.default_rng(seed)
    tm=np.array([1 if bin(i).count('1')%2==0 else -1 for i in range(N)],dtype=np.int64)
    x,E=descent(tm.copy())
    best=(E,x.copy())
    t0=time.time()
    it=0
    while time.time()-t0<tlimit:
        it+=1
        k=rng.integers(kmin,kmax+1)
        idx=rng.choice(N,k,replace=False)
        x[idx]*=-1
        x,E=descent(x)
        if E<best[0]:
            best=(E,x.copy())
            if verbose: print("it",it,"E",E,"t",round(time.time()-t0,1),flush=True)
    return best,it
