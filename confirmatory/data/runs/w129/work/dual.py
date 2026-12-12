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
for (p,q) in [(2,2),(3,3),(4,4),(5,5),(7,7),(3,4),(4,3),(2,3),(3,2),(6,6),(4,7),(7,4),(8,8),(6,7),(7,6),(10,10)]:
    nv=p*q
    # objective: total board weight (maximize) -> minimize -c
    c=np.zeros(nv)
    for y in range(N):
        for x in range(N):
            c[(y%q)*p+(x%p)]-=1
    A=[];b=[]
    for s in shapes:
        for dy in range(q):
            for dx in range(p):
                row=np.zeros(nv)
                for (x,y) in s:
                    row[((y+dy)%q)*p+((x+dx)%p)]-=1
                A.append(row); b.append(-1.0)
    res=linprog(c,A_ub=np.array(A),b_ub=np.array(b),bounds=[(0,1)]*nv,method='highs')
    if res.status==0:
        print(f"period {p}x{q}: bound = {-res.fun:.4f}")
    else:
        print(p,q,"infeasible",res.status)
