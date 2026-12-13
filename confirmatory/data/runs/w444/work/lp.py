import numpy as np, scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds
D=(7,8,9)
s1,s2=D[1]*D[2],D[2]
N=D[0]*D[1]*D[2]
def vid(x,y,z): return x*s1+y*s2+z
nbrs=[[] for _ in range(N)]
for x in range(D[0]):
  for y in range(D[1]):
    for z in range(D[2]):
      v=vid(x,y,z)
      for w in [vid((x+1)%D[0],y,z),vid((x-1)%D[0],y,z),vid(x,(y+1)%D[1],z),vid(x,(y-1)%D[1],z),vid(x,y,(z+1)%D[2]),vid(x,y,(z-1)%D[2])]:
        nbrs[v].append(w)
edges=[]
for v in range(N):
  for w in nbrs[v]:
    if v<w: edges.append((v,w))
E=len(edges)
print("N",N,"E",E)
nx=N; ny=E; nv=N+E
c=np.zeros(nv); c[:N]=-1.0
rows=[];cols=[];data=[];lb=[];ub=[]
r=0
def addrow(d,lo,hi):
  global r
  for k,val in d.items(): rows.append(r);cols.append(k);data.append(val)
  lb.append(lo);ub.append(hi); r+=1
for i,(u,v) in enumerate(edges):
  addrow({u:1,v:1,N+i:-1},-np.inf,1)   # no chord
  addrow({u:-1,N+i:1},-np.inf,0)
  addrow({v:-1,N+i:1},-np.inf,0)
for v in range(N):
  d={}
  for i,(u,w) in enumerate(edges):
    pass
A=np.array([])
# degree rows
inc=[[] for _ in range(N)]
for i,(u,v) in enumerate(edges):
  inc[u].append(i); inc[v].append(i)
for v in range(N):
  d={N+i:1 for i in inc[v]}; d[v]=-2
  addrow(d,-np.inf,0)
d={}
for i in range(E): d[N+i]=1
for v in range(N): d[v]=d.get(v,0)-1
addrow(d,-1,-1)
A=sp.csr_matrix((data,(rows,cols)),shape=(r,nv))
res=milp(c,constraints=LinearConstraint(A,np.array(lb),np.array(ub)),bounds=Bounds(0,1),integrality=np.zeros(nv))
print("LP status",res.status,res.message)
print("LP bound (max sum x) =",-res.fun)
