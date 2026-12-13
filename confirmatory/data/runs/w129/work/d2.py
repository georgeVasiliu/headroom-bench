import numpy as np
from scipy.optimize import linprog
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
p,q=3,4; nv=p*q
c=np.zeros(nv)
for y in range(N):
    for x in range(N):
        c[(y%q)*p+(x%p)]-=1
A=[];b=[]
for s in shapes:
    for dy in range(q):
        for dx in range(p):
            row=np.zeros(nv)
            for (x,y) in s: row[((y+dy)%q)*p+((x+dx)%p)]-=1
            A.append(row); b.append(-1.0)
A=np.array(A); b=np.array(b)
print("shape",A.shape, "rows with all-zero:", (np.abs(A).sum(1)==0).sum())
print("feasible w=1/7 ?", (A@np.full(nv,1/7.)<=b+1e-9).all())
res=linprog(c,A_ub=A,b_ub=b,bounds=[(0,None)]*nv,method='highs')
print(res.status,res.message, -res.fun if res.fun is not None else None)
