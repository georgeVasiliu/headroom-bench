import numpy as np
N=650
def fval(U):
    tot=0.0
    for d in range(1,N+1):
        C=np.cumsum(U[d-1::d],axis=0)
        tot+=np.sum(C*C)
    return tot
def grad(U):
    G=np.zeros_like(U)
    for d in range(1,N+1):
        V=U[d-1::d]
        C=np.cumsum(V,axis=0)
        R=np.cumsum(C[::-1],axis=0)[::-1]
        G[d-1::d]=2*R
    return G
def bm(r,iters,lr,seed):
    rng=np.random.default_rng(seed)
    U=rng.standard_normal((N,r)); U/=np.linalg.norm(U,axis=1,keepdims=True)
    best=1e18;bestU=U.copy()
    for t in range(iters):
        G=grad(U)
        G-=np.sum(G*U,axis=1,keepdims=True)*U
        U=U-lr*G
        U/=np.linalg.norm(U,axis=1,keepdims=True)
        if t%50==0:
            v=fval(U)
            if v<best: best=v;bestU=U.copy()
    v=fval(U)
    if v<best: best=v;bestU=U.copy()
    return best,bestU
for r in [8,16,32,64]:
    b,U=bm(r,1200,0.5,3)
    print("r",r,"SDP",round(b,1),flush=True)
    np.save('U_%d.npy'%r,U)
