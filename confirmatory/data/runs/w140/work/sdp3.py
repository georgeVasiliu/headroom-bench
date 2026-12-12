import numpy as np
N=650
Q=np.load('Q.npy')
w,V=np.linalg.eigh(Q)
print("eigvals bottom:",np.round(w[:6],3))
def fval(U):
    tot=0.0
    for d in range(1,N+1):
        C=np.cumsum(U[d-1::d],axis=0); tot+=np.sum(C*C)
    return tot
def grad(U):
    G=np.zeros_like(U)
    for d in range(1,N+1):
        C=np.cumsum(U[d-1::d],axis=0)
        G[d-1::d]=2*np.cumsum(C[::-1],axis=0)[::-1]
    return G
def bm(U0,iters,seed):
    U=U0.copy(); rng=np.random.default_rng(seed)
    best=fval(U); bestU=U.copy()
    for t in range(iters):
        G=grad(U); G-=np.sum(G*U,axis=1,keepdims=True)*U
        n=np.linalg.norm(G)
        if n<1e-9: break
        step=0.3*(0.999**t)
        U=U-step*G/n
        U/=np.linalg.norm(U,axis=1,keepdims=True)
        if t%20==0:
            v=fval(U)
            if v<best: best=v;bestU=U.copy()
    v=fval(U)
    if v<best: best=v;bestU=U.copy()
    return best,bestU
for r in [2,4,8,16]:
    U0=V[:,:r].copy()
    b,U=bm(U0,400,1)
    print("r",r,"SDP(from eig)",round(b,1),flush=True)
    np.save('Us_%d.npy'%r,U)
