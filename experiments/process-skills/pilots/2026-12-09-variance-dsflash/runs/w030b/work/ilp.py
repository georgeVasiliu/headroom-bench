import sys, time, numpy as np, scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
N=47
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
placements=[]
for s in shapes:
    mh=max(c[1] for c in s); mw=max(c[0] for c in s)
    for r in range(N-mh):
        for c in range(N-mw):
            placements.append([(c+dx)*N+(r+dy) for (dx,dy) in s])
np.save('placements.npy', np.array([sorted(p) for p in placements], dtype=np.int32))
print('nplacements', len(placements), flush=True)
n=len(placements)
rows=[];cols=[]
for j,p in enumerate(placements):
    for cell in p:
        rows.append(cell); cols.append(j)
data=np.ones(len(rows))
A=sp.csr_matrix((data,(rows,cols)),shape=(N*N,n))
c=-np.ones(n)
tl=float(sys.argv[1]); out=sys.argv[2]
t0=time.time()
res=milp(c,constraints=LinearConstraint(A,-np.inf,1.0),integrality=np.ones(n),
         bounds=Bounds(0,1),options={'time_limit':tl,'mip_rel_gap':0.0,'disp':True})
print('status',res.status,res.message, 'obj',-res.fun if res.x is not None else None, 'time',time.time()-t0, flush=True)
if res.x is not None:
    sel=[i for i in range(n) if res.x[i]>0.5]
    with open(out,'w') as f:
        for i in sel:
            p=sorted(placements[i])
            f.write(' '.join('%d %d'%(v//N,v%N) for v in p)+'\n')
    print('wrote',len(sel),flush=True)
