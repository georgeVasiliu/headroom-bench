import numpy as np, sys, json
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orient(P):
    shapes=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        for s in (cur,[(-x,y) for x,y in cur]):
            mx=min(c[0] for c in s); my=min(c[1] for c in s)
            shapes.add(tuple(sorted((x-mx,y-my) for x,y in s)))
    return sorted(shapes)
S=orient(P)
pls=[]
for s in S:
    w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
    for dx in range(N-w+1):
        for dy in range(N-h+1):
            pls.append([(y+dy)*N+x+dx for (x,y) in s])
m=len(pls); n=N*N
A=lil_matrix((n,m))
for i,p in enumerate(pls):
    for c in p: A[c,i]=1
A=csr_matrix(A)
tl=float(sys.argv[1]) if len(sys.argv)>1 else 60
res=milp(c=-np.ones(m),integrality=np.ones(m),bounds=Bounds(0,1),
         constraints=LinearConstraint(A,-np.inf,1.0),
         options={'time_limit':tl,'mip_rel_gap':0.0,'disp':True})
print(res.status,res.message)
if res.x is not None:
    x=np.round(res.x).astype(int)
    sel=[i for i in range(m) if x[i]==1]
    print("pieces",len(sel))
    with open('milp_sol.txt','w') as f:
        for i in sel:
            p=pls[i]
            f.write(' '.join('%d %d'%(c%N,c//N) for c in p)+'\n')
