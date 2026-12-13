import numpy as np
rng=np.random.default_rng(1)
n=8
B=rng.integers(0,5,(n,n)); B=(B+B.T)//2
x=rng.integers(0,2,n)*2-1
Adiag=np.diag(B).copy()
h=B@x-Adiag*x
Ecur=x@B@x
print("E",Ecur)
for it in range(5):
    delta=-2*x*h
    print("delta",delta, "true deltas", [ (np.delete(x,i)@np.delete(np.delete(B,i,0),i,1)@np.delete(x,i)+B[i,i]) - Ecur for i in range(n)])
    i=int(np.argmin(delta))
    Ecur+=delta[i]; xi=x[i]
    h-=2*xi*B[:,i]; h[i]+=2*xi*Adiag[i]
    x[i]=-xi
    print("Ecur",Ecur,"true",x@B@x, "h ok", np.allclose(h, B@x-Adiag*x))
