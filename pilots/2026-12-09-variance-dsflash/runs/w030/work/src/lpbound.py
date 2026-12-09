import numpy as np
from scipy.optimize import linprog
N=47
piece=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cs):
    mx=min(c[0] for c in cs); my=min(c[1] for c in cs)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cs))
shapes=set(); cur=list(piece)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def bound(p,q):
    n=p*q
    rows=[]
    for s in shapes:
        for dx in range(p):
            for dy in range(q):
                row=np.zeros(n)
                for (x,y) in s: row[((x+dx)%p)*q+((y+dy)%q)]+=1
                rows.append(-row)
    A=np.array(rows)
    cnt=np.zeros(n)
    for x in range(N):
        for y in range(N): cnt[(x%p)*q+(y%q)]+=1
    res=linprog(cnt, A_ub=A, b_ub=-np.ones(len(rows)), bounds=[(0,None)]*n, method='highs')
    if res.fun is None: return 'status %d'%res.status
    return res.fun
import sys
for (p,q) in [(1,4),(4,1),(2,2),(2,4),(4,4),(3,4),(4,7),(7,4),(7,7),(5,5),(6,6),(8,8),(7,8),(5,7),(3,7),(7,3),(2,7),(6,7),(5,6),(6,5),(4,5),(5,4),(9,9),(3,5),(5,3)]:
    print(p,q, round(bound(p,q),4))
