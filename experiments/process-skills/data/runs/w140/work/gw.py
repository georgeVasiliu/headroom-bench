import numpy as np, sys
N=650
Q=np.load('Q.npy')
diag=np.diag(Q).copy()
def quench(x):
    x=x.copy()
    g=Q@x
    for _ in range(200):
        dl=-4*x*g+4*diag
        j=int(np.argmin(dl))
        if dl[j]>=0: break
        x[j]=-x[j]
        g+=2*x[j]*Q[:,j]
    return x
def energy(x): return float(x@Q@x)
def bm(r=10,iters=3000,lr=0.5,seed=0,verbose=False):
    rng=np.random.default_rng(seed)
    U=rng.standard_normal((N,r))
    U/=np.linalg.norm(U,axis=1,keepdims=True)
    best=1e18;bestU=None
    for t in range(iters):
        G=Q@U
        val=np.sum(G*U)
        G-=val*U  # project to tangent
        U=U-lr*G
        U/=np.linalg.norm(U,axis=1,keepdims=True)
        if val<best: best=val;bestU=U.copy()
    return best,bestU
for r in [1,2,4,8,16]:
    b,U=bm(r=r,iters=1500,lr=0.3,seed=1)
    # round
    rng=np.random.default_rng(7)
    bestE=1e18;bx=None
    for k in range(30):
        g=rng.standard_normal(U.shape[1])
        x=np.sign(U@g); x[x==0]=1
        x=quench(x); e=energy(x)
        if e<bestE: bestE=e;bx=x
    print("r",r,"SDPval",b,"best quenched E",bestE,flush=True)
    np.save('best_x_%d.npy'%r,bx)
