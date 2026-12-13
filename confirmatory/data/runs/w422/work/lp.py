import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orient(c,t):
    out=[]
    for x,y in c:
        if t&4: x=-x
        for _ in range(t&3):
            x,y=y,-x
        out.append((x,y))
    mx=min(a for a,b in out); my=min(b for a,b in out)
    return [(a-mx,b-my) for a,b in out]
S=set(tuple(sorted(orient(P,t))) for t in range(8))
shapes=[list(s) for s in S]
print(len(shapes))
pls=[]
for sh in shapes:
    w=max(a for a,b in sh); h=max(b for a,b in sh)
    for ox in range(N-w):
        for oy in range(N-h):
            pls.append([(oy+b)*N+(ox+a) for a,b in sh])
m=len(pls)
rows=[];cols=[]
for i,p in enumerate(pls):
    for c in p:
        rows.append(i); cols.append(c)
A=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(m,N*N))
res=linprog(c=np.ones(N*N),A_ub=-A,b_ub=-np.ones(m),bounds=(0,None),method='highs')
print(res.status,res.fun)
