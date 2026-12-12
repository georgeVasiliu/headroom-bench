import numpy as np
from scipy.optimize import linprog
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cs):
    mx=min(c[0] for c in cs); my=min(c[1] for c in cs)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cs))
sh=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for (x,y) in cur]))
sh=sorted(sh)
def bound(px,py):
    cls=[(x%px,y%py) for x in range(N) for y in range(N)]
    keys=sorted(set(cls)); kidx={k:i for i,k in enumerate(keys)}
    cnt=np.zeros(len(keys))
    for c in cls: cnt[kidx[c]]+=1
    # constraint rows: for each orientation and translation offset, weight sum
    A=set()
    for s in sh:
        for dx in range(px):
            for dy in range(py):
                row=[0]*len(keys)
                for a,b in s: row[kidx[((a+dx)%px,(b+dy)%py)]]=1
                A.add(tuple(row))
    A=np.array(sorted(A),dtype=float)
    res=linprog(cnt,A_ub=A,b_ub=np.ones(len(A)),bounds=(0,None),method='highs')
    return res.fun
for (px,py) in [(2,2),(3,3),(4,4),(5,5),(6,6),(7,7),(3,2),(4,3),(6,4),(2,3),(8,8),(4,2)]:
    print(px,py,bound(px,py),flush=True)
