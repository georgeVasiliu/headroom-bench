import numpy as np, sys
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
base=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(base)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
def solve(W,H,tl=30):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    pls=[]
    for s in shapes:
        bw=max(c[0] for c in s); bh=max(c[1] for c in s)
        for oy in range(H-bh):
            for ox in range(W-bw):
                pls.append([idx[(x+ox,y+oy)] for (x,y) in s])
    n=len(pls)
    A=lil_matrix((len(cells),n))
    for j,p in enumerate(pls):
        for i in p: A[i,j]=1
    res=milp(c=-np.ones(n),constraints=LinearConstraint(A.tocsr(),-np.inf,1.0),
             integrality=np.ones(n),bounds=Bounds(0,1),options={'time_limit':tl,'mip_rel_gap':0})
    print("board %dx%d: status=%s best=%s"%(W,H,res.status,-res.fun if res.fun is not None else None), flush=True)
    if res.x is not None:
        sel=[pls[j] for j in range(n) if res.x[j]>0.5]
        print("  pieces used:",len(sel))
        g=[['.']*W for _ in range(H)]
        for j,p in enumerate(sel):
            for i in p:
                x,y=cells[i]; g[y][x]="0123456789abcdefghijklmnopqrstuvwxyz"[j%36]
        for r in g: print("   "+"".join(r))
    return res
for (w,h) in [(7,7),(7,14),(14,14),(10,10)]:
    solve(w,h,20)
