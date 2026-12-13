import random,time
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
def orientations():
    s=set(); cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
N=47
ORS=orientations()
pls=[]
for sh in ORS:
    mx=max(c[0] for c in sh); my=max(c[1] for c in sh)
    for dx in range(N-mx):
        for dy in range(N-my):
            m=0; cells=[]
            for (x,y) in sh:
                cells.append((x+dx,y+dy)); m|=1<<((y+dy)*N+(x+dx))
            pls.append((m,tuple(cells)))
print("placements",len(pls))
bycell=[[] for _ in range(N*N)]
for k,(m,cells) in enumerate(pls):
    for (x,y) in cells: bycell[y*N+x].append(k)
def greedy(rng):
    occ=0; cnt=0
    for c in range(N*N):
        if (occ>>c)&1: continue
        cand=[k for k in bycell[c] if not (pls[k][0]&occ)]
        if not cand: continue
        k=rng.choice(cand); occ|=pls[k][0]; cnt+=1
    return cnt
t=time.time(); best=0
rng=random.Random(1)
for it in range(300):
    v=greedy(rng)
    if v>best: best=v; print("best",best,round(time.time()-t,1),flush=True)
print("final",best,time.time()-t)
