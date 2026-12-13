import numpy as np, itertools, time
from scipy.sparse import csc_matrix
from scipy.optimize import linprog
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
W=H=47
cols=[];rows=[];vals=[]
j=0
for s in shapes:
    mx=max(x for x,y in s); my=max(y for x,y in s)
    for dx in range(W-mx):
        for dy in range(H-my):
            for (x,y) in s:
                rows.append((y+dy)*W+(x+dx)); cols.append(j); vals.append(1.0)
            j+=1
n=j
A=csc_matrix((vals,(rows,cols)),shape=(W*H,n))
t0=time.time()
res=linprog(-np.ones(n),A_ub=A,b_ub=np.ones(W*H),bounds=(0,None),method='highs')
print("status",res.status,res.message[:60],"time",time.time()-t0)
print("LP bound =",-res.fun)
