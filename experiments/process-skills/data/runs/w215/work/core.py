import numpy as np
N=650
W=np.load('/work/W.npy'); Wd=np.diag(W).copy()
def E(x): return int(x@W@x)
def init_g(x): return W@x-Wd*x
def flip(x,g,k):
    x[k]=-x[k]
    gk=g[k]
    g+=2*W[:,k]*x[k]
    g[k]=gk
def descent(x):
    x=x.copy(); g=init_g(x); cur=E(x)
    while True:
        delta=-4*x*g
        k=int(np.argmin(delta))
        if delta[k]>=0: break
        cur+=int(delta[k]); flip(x,g,k)
    return x,cur
