import numpy as np
def cnt(L):
    L=np.array(L); n=L.shape[0]
    inv=np.argsort(L,axis=1)
    S=L[np.arange(n)[None,:,None], inv[:,None,:]]
    S2=np.take_along_axis(S,S,axis=2)
    ar=np.arange(n)
    ok=(S2==ar[None,None,:])&(S!=ar[None,None,:])
    return int(ok.sum()//4)
def check(L):
    L=np.array(L);n=L.shape[0]
    assert all(len(set(r.tolist()))==n for r in L) and all(len(set(L[:,c].tolist()))==n for c in range(n))
def Dm(m):
    n=2*m
    def perm(p,q):
        P=[0]*n
        for e in range(2):
            for i in range(m):
                e2,i2=e,i
                if p: e2,i2=1-e2,(-i2)%m
                e2,i2=e2,(i2+q)%m
                P[e*m+i]=e2*m+i2
        return P
    rows=[perm(p,q) for p in range(2) for q in range(m)]
    return [[rows[r][c] for c in range(n)] for r in range(n)]
def z2k(k):
    n=1<<k
    return [[(r^c) for c in range(n)] for r in range(n)]
def zcyc(n): return [[(r+c)%n for c in range(n)] for r in range(n)]
def prod(L1,L2):
    n1=len(L1);n2=len(L2)
    return [[ L1[a][c]*n2+L2[b][d] for c in range(n1) for d in range(n2)] for a in range(n1) for b in range(n2)]
