import sys
N=int(sys.argv[1]); H=int(sys.argv[2])
base=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set(); cur=base
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
cells=[(x,y) for y in range(N) for x in range(N)]
idx={c:i for i,c in enumerate(cells)}
pls=[]
for s in shapes:
    mw=max(p[0] for p in s); mh=max(p[1] for p in s)
    for dx in range(N-mw):
        for dy in range(N-mh):
            pls.append(tuple(idx[(p[0]+dx,p[1]+dy)] for p in s))
pls=sorted(set(pls))
bycell=[[] for _ in cells]
for p in pls:
    for c in p: bycell[c].append(p)
used=[0]*len(cells)
best=[-1]
sys.setrecursionlimit(10000)
nodes=[0]
def rec(holes,np_):
    nodes[0]+=1
    # find first empty cell
    i=-1
    for j in range(len(cells)):
        if used[j]==0: i=j;break
    if i<0:
        if np_>best[0]: best[0]=np_
        return
    for p in bycell[i]:
        if all(used[c]==0 for c in p):
            for c in p: used[c]=1
            rec(holes,np_+1)
            for c in p: used[c]=0
    if holes<H:
        used[i]=2
        rec(holes+1,np_)
        used[i]=0
rec(0,0)
print("N",N,"holes",H,"best",best[0],"nodes",nodes[0])
