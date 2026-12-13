import random,time,sys
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
sh=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for x,y in cur]))
SH=list(sh)
pls=[]
for s in SH:
    bw=max(x for x,y in s)+1; bh=max(y for x,y in s)+1
    for ox in range(N-bw+1):
        for oy in range(N-bh+1):
            pls.append([ (x+ox)*N+(y+oy) for x,y in s])
by=[[i for i,p in enumerate(pls) if c in p] for c in range(N*N)]
best=0; t0=time.time()
it=0
while time.time()-t0<12:
    it+=1
    used=[False]*(N*N); cnt=0
    order=list(range(N*N)); random.shuffle(order)
    # priority: choose cell with min candidates; iterate cells in random order as tie-break
    rank={c:i for i,c in enumerate(order)}
    remaining=list(range(N*N))
    # naive loop: each step find uncovered cell with fewest feasible placements
    while True:
        alive=[c for c in remaining if not used[c]]
        if not alive: break
        bestc=-1; bestcs=None
        random.shuffle(alive)
        for c in alive:
            cs=[i for i in by[c] if all(not used[x] for x in pls[i])]
            if bestcs is None or len(cs)<len(bestcs):
                bestcs=cs; bestc=c
                if not cs: break
        if not bestcs:
            used[bestc]=True; remaining.remove(bestc); continue
        i=random.choice(bestcs)
        for x in pls[i]: used[x]=True
        cnt+=1
    if cnt>best: best=cnt; print('iter',it,'best',cnt, flush=True)
print('final',best)
