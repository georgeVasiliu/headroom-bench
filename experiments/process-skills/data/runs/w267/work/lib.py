import numpy as np
N=650
def energy(x):
    x=np.asarray(x,dtype=np.int64)
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d-1,N,d):
            t+=x[i]
            E+=t*t
    return int(E)

def buildA():
    A=np.zeros((N,N),dtype=np.int64)
    for d in range(1,N+1):
        L=N//d
        idx=np.arange(d-1,N,d)
        pos=np.arange(1,L+1)
        for a in range(L):
            i=idx[a]
            mx=pos[a:]
            cnt=L-np.maximum(pos[a],mx)+1
            A[i,idx[a:]]+=cnt
            A[idx[a:],i]+=cnt
            A[i,i]-=int(cnt[0])
    return A
