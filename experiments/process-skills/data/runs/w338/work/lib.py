import numpy as np

def score(L):
    n=len(L); A=np.array(L,dtype=np.int64); c=0
    idx=np.arange(n)
    for r1 in range(n):
        a=A[r1]
        for r2 in range(r1+1,n):
            m=np.empty(n,dtype=np.int64); m[a]=A[r2]
            c+=int(np.count_nonzero((m[m]==idx)&(m!=idx)))//2
    return c

def cyc(m):
    n=len(m); seen=[False]*n; out=[]
    for i in range(n):
        if not seen[i]:
            l=0; j=i
            while not seen[j]: seen[j]=True; j=m[j]; l+=1
            out.append(l)
    return tuple(sorted(out))

def enum_reduced(n):
    L=[[-1]*n for _ in range(n)]; res=[]
    rowsym=[set() for _ in range(n)]; colsym=[set() for _ in range(n)]
    def rec(r,c):
        if r==n:
            res.append([row[:] for row in L]); return
        if c==n:
            rec(r+1,1); return
        for v in range(n):
            if v in rowsym[r] or v in colsym[c]: continue
            L[r][c]=v; rowsym[r].add(v); colsym[c].add(v)
            rec(r,c+1)
            rowsym[r].discard(v); colsym[c].discard(v)
            L[r][c]=-1
    L[0]=list(range(n))
    for c in range(n): rowsym[0].add(c); colsym[c].add(c)
    for r in range(1,n):
        L[r][0]=r; rowsym[r].add(r); colsym[0].add(r)
    rec(1,1)
    return res
