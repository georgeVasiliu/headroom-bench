import numpy as np, time, json
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
N=47
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return [list(o) for o in s]
O=orients()
# region: L frame = board minus 42x42 interior (x<42,y<42)
def inreg(x,y):
    return (x>=42 and y<N) or (y>=42 and x<N)
cells=[(x,y) for x in range(N) for y in range(N) if inreg(x,y)]
cid={c:i for i,c in enumerate(cells)}
print('region cells',len(cells))
placements=[]
for o in O:
    mw=max(x for x,y in o); mh=max(y for x,y in o)
    for dx in range(N-mw):
        for dy in range(N-mh):
            pc=[(x+dx,y+dy) for x,y in o]
            if all(inreg(x,y) for x,y in pc):
                placements.append([cid[c] for c in pc])
print('placements',len(placements))
nv=len(placements)
rows=[];cols=[]
for j,p in enumerate(placements):
    for c in p: rows.append(c);cols.append(j)
A=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(cells),nv))
res=milp(c=-np.ones(nv),constraints=[LinearConstraint(A,-np.inf,np.ones(len(cells)))],
         integrality=np.ones(nv),bounds=Bounds(0,1),
         options={'time_limit':40,'mip_rel_gap':0.0,'disp':True})
print(res.status,res.message,res.fun)
x=np.round(res.x).astype(int)
sel=[placements[j] for j in range(nv) if x[j]>0.5]
print('pieces',len(sel))
with open('/work/frame.json','w') as f: json.dump({'cells':cells,'sel':sel},f)
