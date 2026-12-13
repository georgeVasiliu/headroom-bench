import numpy as np, time, sys
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
cur=list(P); shapes=set()
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
SH=sorted(shapes)
pls=[]
for s in SH:
    w=max(a for a,b in s)+1; h=max(b for a,b in s)+1
    for dx in range(N-w+1):
        for dy in range(N-h+1):
            cells=tuple((a+dx)*N+(b+dy) for a,b in s)
            pls.append(cells)
print("placements",len(pls))
rows=[];cols=[]
for j,cs in enumerate(pls):
    for c in cs:
        rows.append(c); cols.append(j)
data=np.ones(len(rows))
A=csr_matrix((data,(rows,cols)),shape=(N*N,len(pls)))
c=-np.ones(len(pls))
res=milp(c=c,constraints=LinearConstraint(A,0,1),integrality=np.ones(len(pls)),bounds=Bounds(0,1),
         options={'time_limit':float(sys.argv[1]),'mip_rel_gap':0,'disp':False,'presolve':True})
print(res.status,res.message,res.fun)
x=np.round(res.x).astype(int) if res.x is not None else None
if x is not None:
    sel=[j for j in range(len(pls)) if x[j]>0.5]
    print("pieces",len(sel))
    # validity check
    used=set(); ok=True
    for j in sel:
        for cc in pls[j]:
            if cc in used: ok=False
            used.add(cc)
    print("valid",ok)
    if ok:
        with open('sol_milp.txt','w') as f:
            for j in sel:
                f.write(' '.join('%d %d'%(cc%N,cc//N) for cc in pls[j])+'\n')
