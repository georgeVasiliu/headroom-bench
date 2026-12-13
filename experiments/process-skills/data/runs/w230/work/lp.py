import numpy as np
from scipy.optimize import linprog
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
cur=list(P); shapes=set()
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
N=47
def bound(p,q,verbose=True):
    cls=[(x%p,y%q) for x in range(N) for y in range(N)]
    b=np.zeros(p*q)
    for c in cls: b[c[0]*q+c[1]]+=1
    types=[]
    for s in shapes:
        for a in range(p):
            for bb in range(q):
                v=np.zeros(p*q)
                for (x,y) in s: v[((x+a)%p)*q+((y+bb)%q)]+=1
                types.append(v)
    # unique
    T=[]
    for v in types:
        if not any(np.allclose(v,u) for u in T): T.append(v)
    T=np.array(T)
    n=len(T)
    res=linprog(c=-np.ones(n), A_ub=T.T, b_ub=b, bounds=[(0,None)]*n, method='highs')
    if verbose: print(f"p={p} q={q} classes={p*q} types={n} LPmax={-res.fun:.4f}")
    return -res.fun, T, b
for (p,q) in [(2,2),(3,3),(4,4),(2,4),(4,2),(2,3),(3,2),(5,5),(3,4),(4,3),(6,6),(2,6),(7,7)]:
    bound(p,q)
