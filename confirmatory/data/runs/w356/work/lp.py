import numpy as np, itertools
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orient(P):
    shapes=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        for s in (cur,[(-x,y) for x,y in cur]):
            mx=min(c[0] for c in s); my=min(c[1] for c in s)
            shapes.add(tuple(sorted((x-mx,y-my) for x,y in s)))
    return sorted(shapes)
S=orient(P)
pls=[]
for s in S:
    w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
    for dx in range(N-w+1):
        for dy in range(N-h+1):
            pls.append([ (y+dy)*N+x+dx for (x,y) in s])
print("placements",len(pls))
# full LP dual: min sum w  s.t. for each placement sum w >= 1, w>=0
m=len(pls); n=N*N
A=lil_matrix((m,n))
for i,p in enumerate(pls):
    for c in p: A[i,c]=1
A=csr_matrix(A)
res=linprog(np.ones(n),A_ub=-A,b_ub=-np.ones(m),bounds=(0,None),method='highs')
print("full LP dual bound:",res.fun)
