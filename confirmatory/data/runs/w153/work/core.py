import numpy as np
N=650
A=np.load('A.npy'); Adiag=4*np.diag(A)
def E_of(x):
    x=np.asarray(x,dtype=np.int64); return int(x@A@x)
def per_d(x):
    out=[]
    for d in range(1,N+1):
        s=np.cumsum(x[d-1::d]); out.append(int((s*s).sum()))
    return out
def descend(x,g):
    while True:
        d=-4*x*g+Adiag
        p=int(np.argmin(d))
        if d[p]>=0: return x,g
        xp=x[p]; x[p]=-xp; g-=2*xp*A[:,p]
def save(x,path='best.txt'):
    open(path,'w').write(''.join('+' if v>0 else '-' for v in x))
