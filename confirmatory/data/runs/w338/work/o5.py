import itertools, numpy as np, pickle
n=5
def enum_firstrow_id(n):
    L=[[-1]*n for _ in range(n)]; res=[]
    rowsym=[set() for _ in range(n)]; colsym=[set() for _ in range(n)]
    L[0]=list(range(n))
    for c in range(n): rowsym[0].add(c); colsym[c].add(c)
    def rec(r,c):
        if r==n: res.append([row[:] for row in L]); return
        if c==n: rec(r+1,0); return
        for v in range(n):
            if v in rowsym[r] or v in colsym[c]: continue
            L[r][c]=v; rowsym[r].add(v); colsym[c].add(v)
            rec(r,c+1)
            rowsym[r].discard(v); colsym[c].discard(v); L[r][c]=-1
    rec(1,0)
    return res
base=enum_firstrow_id(n)
print('with first row id:',len(base))
# all perms of 5
perms=list(itertools.permutations(range(n)))
pidx={p:i for i,p in enumerate(perms)}
comp=np.zeros((120,120),dtype=np.int64)
for i,p in enumerate(perms):
    for j,q in enumerate(perms):
        comp[i,j]=pidx[tuple(p[q[k]] for k in range(n))]
inv=np.array([pidx[tuple(sorted(range(n),key=lambda k:p[k]))] for p in perms])
def g(p):
    return sum(1 for k in range(n) if p[p[k]]==k)
gv=np.array([g(p) for p in perms])
# all squares: symbol permutation of base
allSq=[]
for L in base:
    for sp in perms:
        allSq.append([[sp[v] for v in row] for row in L])
print('total squares',len(allSq))
# represent each square as array of row-perm indices
def rows_as_perm(L):
    return np.array([pidx[tuple(row)] for row in L])
S=np.array([rows_as_perm(L) for L in allSq])
print(S.shape)
np.save('S5.npy',S)
# I(tau) for each
def Iof(L):
    A=np.array(L); c=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            m=np.empty(n,dtype=np.int64); m[A[r1]]=A[r2]
            c+=int(np.count_nonzero((m[m]==np.arange(n))&(m!=np.arange(n))))//2
    return c
Is=np.array([Iof(L) for L in allSq])
np.save('I5.npy',Is)
print('I dist',np.unique(Is,return_counts=True))
np.save('permdata.npy',np.array([0]))
import json
pickle.dump((perms,pidx,inv),open('perms5.pkl','wb'))
