import numpy as np, scipy.sparse as sp, time, sys
from scipy.optimize import milp,LinearConstraint,Bounds
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
 mx=min(x for x,y in c);my=min(y for x,y in c)
 return tuple(sorted((x-mx,y-my) for x,y in c))
S=set();c=list(P)
for _ in range(4):
 c=[(y,-x) for x,y in c];S.add(norm(c));S.add(norm([(-x,y) for x,y in c]))
pls=[]
for s in S:
 w=max(x for x,y in s)+1;h=max(y for x,y in s)+1
 for y in range(48-h):
  for x in range(48-w):pls.append(tuple(y*47+x+dy*47+dx for dx,dy in s))
print('placements',len(pls),flush=True)
rows=[];cols=[]
for j,p in enumerate(pls):
 for c in p:rows.append(c);cols.append(j)
A=sp.csc_matrix((np.ones(len(rows)),(rows,cols)),shape=(2209,len(pls)))
con=LinearConstraint(A,lb=0,ub=1)
t=time.time()
r=milp(-np.ones(len(pls)),integrality=np.ones(len(pls)),bounds=Bounds(0,1),constraints=con,options={'time_limit':float(sys.argv[1]) if len(sys.argv)>1 else 40,'mip_rel_gap':0.0,'disp':True})
print(r.message,'fun',r.fun,'bound',getattr(r,'mip_dual_bound',None),'gap',getattr(r,'mip_gap',None),'time',time.time()-t,flush=True)
if r.x is not None:
 sel=np.where(r.x>.5)[0]
 with open('/work/milp_solution.txt','w') as f:
  for j in sel:
   f.write(' '.join(f'{z%47} {z//47}' for z in pls[j])+'\n')
 print('wrote',len(sel),flush=True)
