import sys
sys.setrecursionlimit(100000)
from lib import OR
W=H=14
cells=[(x,y) for x in range(W) for y in range(H)]
idx={c:i for i,c in enumerate(cells)}
pl=[]
for oi,o in enumerate(OR):
    for dx in range(W):
        for dy in range(H):
            m=0; cc=[]
            for (px,py) in o:
                c=((px+dx)%W,(py+dy)%H); cc.append(c); m|=1<<idx[c]
            if len(set(cc))==7: pl.append((m,tuple(cc)))
bycell=[[] for _ in cells]
for m,cc in pl:
    for c in cc: bycell[idx[c]].append((m,cc))
full=(1<<len(cells))-1
sol=[]
def rec(cov):
    if cov==full: return True
    i=0
    while cov>>i&1: i+=1
    for m,cc in bycell[i]:
        if m&cov: continue
        sol.append(cc)
        if rec(cov|m): return True
        sol.pop()
    return False
print(rec(0), len(sol))
g=[['.']*W for _ in range(H)]
sym='ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'
for k,cc in enumerate(sol):
    for (x,y) in cc: g[y][x]=sym[k%len(sym)]
for row in g: print(''.join(row))
# check period
import itertools
for p in range(1,14):
    if all(g[y][x]==g[y][(x+p)%W] for y in range(H) for x in range(W)):
        print("x-period",p)
for p in range(1,14):
    if all(g[y][x]==g[(y+p)%H][x] for y in range(H) for x in range(W)):
        print("y-period",p)
