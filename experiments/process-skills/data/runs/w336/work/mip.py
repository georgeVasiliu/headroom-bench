import numpy as np, time, sys
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
N=47
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=P
for _ in range(4):
    cur=[(b,-a) for a,b in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-a,b) for a,b in cur]))
shapes=list(shapes)
pls=[]
for sh in shapes:
    w=max(a for a,b in sh); h=max(b for a,b in sh)
    for ox in range(N-w):
        for oy in range(N-h):
            pls.append([(oy+b)*N+(ox+a) for a,b in sh])
np_=len(pls)
rows=[];cols=[];data=[]
for j,p in enumerate(pls):
    for c in p:
        rows.append(c);cols.append(j);data.append(1.0)
A=csr_matrix((data,(rows,cols)),shape=(N*N,np_))
cons=[LinearConstraint(A,-np.inf,1.0)]
# upper bound 314 on number of pieces
A2=csr_matrix(np.ones((1,np_)))
cons.append(LinearConstraint(A2,-np.inf,314.0))
c=-np.ones(np_)
t0=time.time()
res=milp(c,constraints=cons,integrality=np.ones(np_),bounds=Bounds(0,1),
         options={'time_limit':float(sys.argv[1]) if len(sys.argv)>1 else 60,'mip_rel_gap':0.0,'disp':False})
print('status',res.status,res.message,'time',time.time()-t0)
print('fun',res.fun)
if res.x is not None:
    x=np.round(res.x).astype(int)
    sel=[j for j in range(np_) if x[j]]
    print('pieces',len(sel))
    used=set();ok=True
    for j in sel:
        for c_ in pls[j]:
            if c_ in used: ok=False
            used.add(c_)
    print('valid',ok)
    with open('/work/best.txt','w') as f:
        for j in sel:
            f.write(' '.join(f'{c%N} {c//N}' for c in pls[j])+'\n')
