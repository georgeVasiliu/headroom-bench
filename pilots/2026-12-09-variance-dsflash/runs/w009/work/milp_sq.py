import numpy as np, sys, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(s):
    mx=min(c[0] for c in s); my=min(c[1] for c in s)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in s))
cur=list(P); S=set()
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for (x,y) in cur]))
SH=[list(s) for s in S]
def build(W,H):
    n=W*H
    plist=[]
    for s in SH:
        w=max(c[0] for c in s); h=max(c[1] for c in s)
        for dx in range(W-w):
            for dy in range(H-h):
                plist.append([(c[0]+dx)*1+(c[1]+dy)*W for c in s])
    plist=[sorted(x) for x in plist]
    plist=sorted(set(map(tuple,plist)))
    rows=[];cols=[]
    for j,pl in enumerate(plist):
        for c in pl: rows.append(c); cols.append(j)
    A=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(n,len(plist)))
    return A,plist
for (W,H) in [(7,7),(8,8),(10,10),(12,12),(14,14),(16,16),(21,21),(28,28)]:
    A,pl=build(W,H)
    t=time.time()
    res=milp(c=-np.ones(len(pl)),constraints=LinearConstraint(A,0,1),integrality=np.ones(len(pl)),bounds=Bounds(0,1),options={'time_limit':20})
    ub=W*H//7
    print(W,H,'max=',-res.fun if res.fun is not None else None,'ub=',ub,'status',res.status,res.message[:40],'t=%.1f'%(time.time()-t),flush=True)
