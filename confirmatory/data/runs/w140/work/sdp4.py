import numpy as np
N=650
Q=np.load('Q.npy')
w,V=np.linalg.eigh(Q)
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
def norm(U): return U/np.linalg.norm(U,axis=1,keepdims=True)
def bm(U0,iters,seed,step0=0.5):
    U=norm(U0); best=fval(U); bestU=U.copy()
    for t in range(iters):
        G=grad(U); G-=np.sum(G*U,axis=1,keepdims=True)*U
        n=np.linalg.norm(G)
        if n<1e-12: break
        U=norm(U-step0*(0.9995**t)*G/n)
        if t%10==0:
            v=fval(U)
            if v<best: best=v;bestU=U.copy()
    v=fval(U)
    if v<best: best=v;bestU=U.copy()
    return best,bestU
rng=np.random.default_rng(0)
for r in [4,8,16,32]:
    U0=V[:,:r]*1.0
    b,U=bm(U0,600,1)
    print("r",r,"SDP(eig init)",round(b,1),flush=True)
    np.save('Ws_%d.npy'%r,U)
    b2,U2=bm(rng.standard_normal((N,r)),600,2)
    print("r",r,"SDP(rand init)",round(b2,1),flush=True)
