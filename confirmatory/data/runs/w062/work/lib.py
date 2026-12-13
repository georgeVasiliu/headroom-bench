import numpy as np

def count(L):
    n=len(L)
    L=np.asarray(L,dtype=np.int64)
    tot=0
    for i in range(n):
        for j in range(i+1,n):
            p=np.empty(n,dtype=np.int64)
            p[L[i]]=L[j]
            # count 2-cycles
            q=p[p]
            tot+=int(np.sum((q==np.arange(n))&(p>np.arange(n))))
    return tot

def dicyclic_dihedral(n):
    # dihedral group of order n=2m: elements (a,t) a in Z_m, t in 0/1; mult: (a,t)(b,u)=(a+(-1)^t b, t+u)
    m=n//2
    el=[(a,t) for t in range(2) for a in range(m)]
    idx={e:i for i,e in enumerate(el)}
    L=[[0]*n for _ in range(n)]
    for i,(a,t) in enumerate(el):
        for j,(b,u) in enumerate(el):
            s=(a+(-1)**t*b)%m
            L[i][j]=idx[(s,(t+u)%2)]
    return L

def zn(n):
    return [[(i+j)%n for j in range(n)] for i in range(n)]
