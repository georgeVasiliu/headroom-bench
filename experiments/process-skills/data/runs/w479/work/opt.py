import numpy as np, sys, time, random
N=650
A=np.zeros((N+1,N+1),dtype=np.int64)
for d in range(1,N+1):
    n=N//d
    for i in range(1,n+1):
        for j in range(1,n+1):
            A[i*d,j*d]+= n-max(i,j)+1
Ad=A.diagonal().copy()
# work with index 1..N, use arrays of length N+1 with 0 unused
def energy(x):
    return int(x@A@x)

def descent(x,g,order_iter=...):
    pass

def run(seed, x, iters=200000, verbose=False):
    g=A@x
    E=int(x@g)
    best=x.copy(); bestE=E
    for it in range(iters):
        # random sweep
        for i in range(1,N+1):
            d=-4*x[i]*g[i]+4*Ad[i]
            if d<0:
                x[i]=-x[i]
                g+=2*x[i]*A[:,i]  # careful: new x_i = -old; x_i' - x_i = -2*old
                E+=d
        # after sweep E should equal x@g
        if E<bestE:
            bestE=E; best=x.copy()
    return best,bestE

if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
    bestE=10**18; best=None
    t0=time.time()
    while time.time()-t0< float(sys.argv[2] if len(sys.argv)>2 else 20):
        x=np.zeros(N+1,dtype=np.int64)
        x[1:]=rng.choice([-1,1],N)
        xb,Eb=run(0,x,iters=200)
        if Eb<bestE:
            bestE=Eb; best=xb.copy()
            print(bestE, flush=True)
    np.save('best.npy',best)
    print('final',bestE)
