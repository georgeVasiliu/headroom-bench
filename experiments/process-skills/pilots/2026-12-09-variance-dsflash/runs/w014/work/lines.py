import numpy as np, json, math, time
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
from math import gcd
N=23
# 1D maxima for length L (positions 0..L-1), pattern-free
def onedmax(L):
    best=0
    # brute force DFS
    import sys
    sys.setrecursionlimit(10000)
    cur=[]
    def rec(pos,mask,cnt):
        nonlocal best
        if pos==L:
            best=max(best,cnt); return
        if cnt+(L-pos)<=best: return
        ok=True
        for d in range(1,(pos//3)+1):
            if (mask>>(pos-3*d))&1 and (((mask>>(pos-2*d))&1) or ((mask>>(pos-d))&1)):
                ok=False;break
        if ok: rec(pos+1,mask|(1<<pos),cnt+1)
        rec(pos+1,mask,cnt)
    rec(0,0,0)
    return best
M={L:onedmax(L) for L in range(1,24)}
print(M)
# enumerate lines
lines=[]
dirs=[]
for dx in range(-(N-1),N):
    for dy in range(-(N-1),N):
        if dx==0 and dy==0: continue
        if gcd(abs(dx),abs(dy))!=1: continue
        if dx<0 or (dx==0 and dy<0): continue
        dirs.append((dx,dy))
print("dirs",len(dirs))
seen=set()
for (dx,dy) in dirs:
    for x0 in range(N):
        for y0 in range(N):
            # only starts (no predecessor inside)
            px,py=x0-dx,y0-dy
            if 0<=px<N and 0<=py<N: continue
            pts=[]
            x,y=x0,y0
            while 0<=x<N and 0<=y<N:
                pts.append(x*N+y); x+=dx; y+=dy
            if len(pts)>=3:
                lines.append(pts)
print("lines>=3",len(lines))
rows=[i for i,l in enumerate(lines) for _ in l]
cols=[v for l in lines for v in l]
A=coo_matrix((np.ones(len(cols)),(rows,cols)),shape=(len(lines),529)).tocsr()
b=np.array([M[len(l)] for l in lines],dtype=float)
t0=time.time()
res=linprog(-np.ones(529),A_ub=A,b_ub=b,bounds=(0,1),method='highs')
print("lineLP obj",-res.fun,"time",time.time()-t0)
np.save('lineA.npy',A.toarray()); np.save('lineb.npy',b)
x=res.x
print("x hist: >0.99",(x>0.99).sum(),"in(.5,1)",((x>0.5)&(x<=0.99)).sum(),"in(0,.5)",((x>0)&(x<=0.5)).sum())
