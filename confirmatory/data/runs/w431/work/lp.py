import numpy as np
from scipy.optimize import linprog
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
N=47
plac=[]
for s in shapes:
    w=max(x for x,y in s); h=max(y for x,y in s)
    for ty in range(N-h):
        for tx in range(N-w):
            plac.append([(ty+dy)*N+tx+dx for dx,dy in s])
np_=len(plac); print("placements",np_)
A=np.zeros((np_,N*N),dtype=np.float64)
for i,p in enumerate(plac):
    A[i,p]=1.0
res=linprog(-np.ones(N*N),A_ub=A,b_ub=np.ones(np_),bounds=(0,None),method='highs')
print(res.status,res.message)
print("LP bound",-res.fun)
