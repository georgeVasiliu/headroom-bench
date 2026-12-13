import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for (x,y) in cur]))
S=[list(s) for s in S]
N=47
rows=[];cols=[]
r=0
for s in S:
    mx=max(p[0] for p in s); my=max(p[1] for p in s)
    for dy in range(N-my):
        for dx in range(N-mx):
            for (x,y) in s:
                rows.append(r); cols.append((y+dy)*N+(x+dx))
            r+=1
data=np.ones(len(rows))
A=csr_matrix((data,(rows,cols)),shape=(r,N*N))
c=-np.ones(N*N)
res=linprog(c,A_ub=A,b_ub=np.ones(r),bounds=(0,None),method='highs')
print(res.status, res.message)
print("LP bound =",-res.fun, " => max pieces <=", int(np.floor(-res.fun+1e-9)))
