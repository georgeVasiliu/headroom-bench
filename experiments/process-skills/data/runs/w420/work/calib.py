import numpy as np, time
def buildA(N):
    A=np.zeros((N,N),dtype=np.int64)
    for d in range(1,N+1):
        L=N//d
        idx=np.arange(1,L+1)*d
        M=np.maximum.outer(np.arange(L),np.arange(L))
        B=(L-M)
        A[np.ix_(idx-1,idx-1)]+=B
    return A
def energy_np(x,N):
    tot=0
    for d in range(1,N+1):
        cs=np.cumsum(x[d-1::d]); tot+=int(np.sum(cs*cs))
    return tot
def tabu(x0,A,diag,N,iters,tenure,rng,bg):
    x=x0.copy(); y=A@x; E=int(x@y)
    tabu=np.zeros(N,dtype=np.int64); bE,bx=E,x.copy()
    for it in range(1,iters+1):
        delta=-4*x*y+4*diag
        allowed=(tabu<=it)|((E+delta)<bg[0])
        dd=np.where(allowed,delta,np.int64(10**15))
        i=int(np.argmin(dd))
        x[i]=-x[i]; y+=2*x[i]*A[:,i]; E+=int(delta[i])
        tabu[i]=it+tenure+int(rng.integers(0,tenure))
        if E<bE: bE,bx=E,x.copy()
        if E<bg[0]: bg[0]=E; bg[1]=x.copy()
    return bE,bx
for N in [20,30,40,60,100,200,650]:
    A=buildA(N); diag=np.diag(A).copy()
    lb=sum(-(-(N//d)//2) for d in range(1,N+1))
    rng=np.random.default_rng(7)
    bg=[10**9,None]
    t0=time.time()
    iters=200000 if N<=100 else 100000
    while time.time()-t0<6:
        x0=rng.choice(np.array([-1,1],dtype=np.int64),N)
        tabu(x0,A,diag,N,iters,15,rng,bg)
    print("N",N,"LB",lb,"best",bg[0],"ratio",round(bg[0]/lb,3),"t",round(time.time()-t0,1),flush=True)
