import numpy as np, scipy.sparse as sp
from scipy.optimize import linprog
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
placements=[]
for o in S:
    w=max(p[0] for p in o); h=max(p[1] for p in o)
    for dx in range(N-w):
        for dy in range(N-h):
            placements.append([(x+dx)+(y+dy)*N for x,y in o])
np_=len(placements)
rows=[];cols=[]
for j,p in enumerate(placements):
    for c in p: rows.append(c); cols.append(j)
A=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(N*N,np_))
c=-np.ones(np_)
res=linprog(c,A_ub=A,b_ub=np.ones(N*N),bounds=(0,1),method='highs')
print("LP status",res.status,"bound",-res.fun)
np.save('placements.npy',np.array(placements,dtype=np.int16))
import pickle
pickle.dump(placements,open('pl.pkl','wb'))
