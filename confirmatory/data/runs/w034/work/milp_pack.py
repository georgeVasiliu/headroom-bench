import numpy as np, json, time, sys
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def rots(c):
    out=set(); cur=list(c)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        out.add(norm(cur)); out.add(norm([(-x,y) for x,y in cur]))
    return out
sh=sorted(rots(P))
rows=[]; cols=[]
cands=[]
for s in sh:
    w=max(x for x,y in s)+1;h=max(y for x,y in s)+1
    for oy in range(N-h+1):
        for ox in range(N-w+1):
            cells=[(ox+x,oy+y) for x,y in s]
            j=len(cands);cands.append(cells)
            for x,y in cells:
                rows.append(y*N+x);cols.append(j)
n=len(cands); m=N*N
data=np.ones(len(rows))
A=coo_matrix((data,(rows,cols)),shape=(m,n)).tocsr()
c=-np.ones(n)
integrality=np.ones(n)
bounds=Bounds(np.zeros(n),np.ones(n))
lc=LinearConstraint(A, -np.inf*np.ones(m), np.ones(m))
tl=float(sys.argv[1]) if len(sys.argv)>1 else 30
print('vars',n,'constraints',m,'time',tl,flush=True)
t0=time.time()
res=milp(c, integrality=integrality, bounds=bounds, constraints=lc,
         options={'time_limit':tl,'mip_rel_gap':0.0,'threads':1,'disp':True})
print('status',res.status,res.message,'obj',res.fun,'time',time.time()-t0,flush=True)
if res.x is not None:
    xs=np.round(res.x).astype(int)
    sel=np.where(xs>0)[0]
    print('selected',len(sel))
    with open('milp_solution.txt','w') as f:
        for j in sel:
            f.write(' '.join(f'{x} {y}' for x,y in cands[j])+'\n')
    json.dump([cands[j] for j in sel],open('milp_solution.json','w'))
