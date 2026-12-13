import numpy as np, sys, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def shapes():
    out=set(); cur=P
    for r in range(4):
        for f in (0,1):
            s=[(-x if f else x,y) for (x,y) in cur]
            mx=min(a for a,b in s); my=min(b for a,b in s)
            out.add(tuple(sorted((a-mx,b-my) for a,b in s)))
        cur=[(y,-x) for (x,y) in cur]
    return sorted(out)
SH=shapes()
def solve(W,H,tl=60):
    n=W*H
    pls=[]
    for s in SH:
        bw=max(a for a,b in s); bh=max(b for a,b in s)
        for dy in range(H-bh):
            for dx in range(W-bw):
                pls.append([ (y+dy)*W+(x+dx) for x,y in s])
    rows=[];cols=[];vals=[]
    for j,p in enumerate(pls):
        for c in p: rows.append(c);cols.append(j);vals.append(1)
    A=csc_matrix((vals,(rows,cols)),shape=(n,len(pls)))
    res=milp(c=-np.ones(len(pls)),constraints=LinearConstraint(A,-np.inf,1),integrality=np.ones(len(pls)),
             bounds=Bounds(0,1),options={'time_limit':tl,'mip_rel_gap':0})
    x=np.round(res.x).astype(int)
    return int(x.sum()), res.message, res.mip_dual_bound
for (W,H) in [(14,14),(21,14),(21,21),(28,21),(28,28)]:
    t=time.time(); s,msg,db=solve(W,H,40)
    print(W,H,"max=",s,"dual=",db,msg, "%.1fs"%(time.time()-t),flush=True)
