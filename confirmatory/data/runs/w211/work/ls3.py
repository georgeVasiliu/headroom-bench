import numpy as np
N=650
A=np.load('A.npy'); Adiag=np.diag(A).copy()
def E(x): return int(x@A@x)
def descend(x, maxit=300000):
    x=x.copy(); h=A@x-Adiag*x; Ecur=E(x)
    for it in range(maxit):
        delta=-4*x*h
        i=int(np.argmin(delta))
        if delta[i]>=0: break
        Ecur+=delta[i]; xi=x[i]
        h-=2*xi*A[:,i]; h[i]+=2*xi*Adiag[i]
        x[i]=-xi
    assert Ecur==E(x), (Ecur,E(x))
    return x,Ecur
rng=np.random.default_rng(0)
for t in range(6):
    x=rng.integers(0,2,N+1)*2-1; x[0]=0
    xs,e=descend(x); print("rand start ->",e)
x=np.zeros(N+1,dtype=np.int64); x[1:]=[1 if i%2 else -1 for i in range(1,N+1)]
xs,e=descend(x); print("alt start ->",e)
np.save('best_ls.npy',xs)
