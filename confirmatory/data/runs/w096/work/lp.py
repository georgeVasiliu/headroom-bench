import numpy as np
from scipy.optimize import linprog
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
N=47
best=None
for p in range(2,13):
  for q in range(2,13):
    if p*q>120: continue
    n=p*q
    c=np.zeros(n)
    for x in range(N):
      for y in range(N):
        c[(x%p)*q+(y%q)]+=1
    A=[];b=[]
    for s in shapes:
      for a in range(p):
        for bb in range(q):
          row=np.zeros(n)
          for (dx,dy) in s:
            row[((dx+a)%p)*q+((dy+bb)%q)]+=1
          A.append(-row);b.append(-1.0)
    res=linprog(c,A_ub=np.array(A),b_ub=np.array(b),bounds=[(0,None)]*n,method='highs')
    if res.status==0:
      val=res.fun
      if best is None or val<best[0]: best=(val,p,q)
print(best)
