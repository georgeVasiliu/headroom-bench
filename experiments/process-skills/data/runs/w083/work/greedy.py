import random,time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells);my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set();cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur));SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)
W=H=47
by_cell={}
for (x,y) in [(x,y) for x in range(W) for y in range(H)]: by_cell[(x,y)]=[]
for s in SH:
    w=max(c[0] for c in s)+1;h=max(c[1] for c in s)+1
    for ox in range(W-w+1):
        for oy in range(H-h+1):
            cells=tuple(sorted((c[0]+ox,c[1]+oy) for c in s))
            for c in cells: by_cell[c].append(cells)

def greedy(order_seed=0, rng=None):
    occ=set(); placed=[]
    for (x,y) in order:
        if (x,y) in occ: continue
        cands=[c for c in by_cell[(x,y)] if not any(cc in occ for cc in c)]
        if not cands: continue
        ch=rng.choice(cands)
        for cc in ch: occ.add(cc)
        placed.append(ch)
    return placed

order=[(x,y) for y in range(H) for x in range(W)]
rng=random.Random(1)
best=0
t0=time.time()
for it in range(300):
    p=greedy(rng=rng)
    if len(p)>best:
        best=len(p); bestp=p
        print(it,best,round(time.time()-t0,2))
print("BEST",best)
