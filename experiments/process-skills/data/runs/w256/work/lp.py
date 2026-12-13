import numpy as np, time
from scipy.sparse import csr_matrix
from scipy.optimize import linprog
W=H=47; NC=W*H
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
pls=[]
for s in shapes:
    bw=max(x for x,y in s); bh=max(y for x,y in s)
    for oy in range(H-bh):
        for ox in range(W-bw):
            pls.append([(x+ox)+W*(y+oy) for x,y in s])
N=len(pls)
rows=[];cols=[]
for j,p in enumerate(pls):
    for c in p: rows.append(c); cols.append(j)
A=csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(NC,N))
# primal: max sum x  s.t. A x <= 1, x>=0  =>  min -1
t=time.time()
res=linprog(-np.ones(N),A_ub=A,b_ub=np.ones(NC),bounds=(0,None),method='highs')
print("LP max packing =",-res.fun,"time",time.time()-t, res.status)
# dual
res2=linprog(np.ones(NC),A_ub=-A.T,b_ub=-np.ones(N),bounds=(0,None),method='highs')
print("fractional cover =",res2.fun)
y=res2.x
np.save("/work/dual.npy",y)
# also integer rounding info
print("max y",y.max(),"min y",y.min())
