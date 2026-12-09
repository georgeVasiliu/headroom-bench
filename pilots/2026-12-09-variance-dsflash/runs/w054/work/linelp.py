import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
N=23
M1={}
def m1(n):
    best=[0,0]
    def ok(mask,i):
        idx=[x for x in range(i) if mask>>x&1]
        for ii in range(len(idx)):
            for jj in range(ii+1,len(idx)):
                a,b=idx[ii],idx[jj]
                if (b-a)==2*(i-b) or (i-b)==2*(b-a): return False
        return True
    def dfs(i,mask,cur):
        if i==n:
            if cur>best[0]: best[0]=cur
            return
        if cur+(n-i)<=best[0]: return
        if ok(mask,i): dfs(i+1,mask|(1<<i),cur+1)
        dfs(i+1,mask,cur)
    dfs(0,0,0)
    return best[0]
for k in range(1,24): M1[k]=m1(k)
print(M1)
import math
dirs=set()
for dx in range(-N+1,N):
    for dy in range(-N+1,N):
        if dx==0 and dy==0: continue
        g=math.gcd(abs(dx),abs(dy))
        ax,ay=dx//g,dy//g
        if (ax,ay)<(0,0): ax,ay=-ax,-ay
        dirs.add((ax,ay))
print(len(dirs))
rows=[];b=[]
for (dx,dy) in dirs:
    # all lines: start points that can't be extended backwards
    for x in range(N):
        for y in range(N):
            px,py=x-dx,y-dy
            if 0<=px<N and 0<=py<N: continue
            pts=[]
            cx,cy=x,y
            while 0<=cx<N and 0<=cy<N:
                pts.append(cx*N+cy); cx+=dx; cy+=dy
            rows.append(pts); b.append(M1[len(pts)])
print("lines",len(rows))
data=[];ri=[];ci=[]
for i,p in enumerate(rows):
    for v in p: ri.append(i);ci.append(v);data.append(1.0)
A=csr_matrix((data,(ri,ci)),shape=(len(rows),N*N))
res=linprog(-np.ones(N*N),A_ub=A,b_ub=np.array(b,dtype=float),bounds=[(0,1)]*(N*N),method='highs')
print(res.status,-res.fun)
