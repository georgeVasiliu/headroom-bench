import numpy as np
from scipy.optimize import linprog
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
S=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
for (p,q) in [(7,8),(8,8),(7,14),(14,14),(7,16),(10,12),(12,14)]:
    cells=[(x,y) for y in range(q) for x in range(p)]
    idx={c:i for i,c in enumerate(cells)}
    rows=[]
    for s in S:
        w=max(a for a,b in s)+1; h=max(b for a,b in s)+1
        for ox in range(p):
            for oy in range(q):
                rows.append([idx[((ox+a)%p,(oy+b)%q)] for a,b in s])
    A=np.zeros((len(rows),p*q))
    for i,r in enumerate(rows): A[i,r]=-1
    res=linprog(np.ones(p*q),A_ub=A,b_ub=-np.ones(len(rows)),bounds=(0,None),method='highs')
    print(p,q,"bound pieces",res.fun,"density",res.fun*7/(p*q), "per-cell", res.fun/(p*q))
