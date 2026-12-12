import random, sys
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells);my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set();cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur));SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)
pls=[]
for s in SH:
    w=max(c[0] for c in s)+1;h=max(c[1] for c in s)+1
    for ox in range(N-w+1):
        for oy in range(N-h+1):
            pls.append(tuple((c[0]+ox)*N+(c[1]+oy) for c in s))
cellpl=[[] for _ in range(N*N)]
for pi,pl in enumerate(pls):
    for c in pl: cellpl[c].append(pi)

def load(fn):
    occ=[-1]*(N*N); chosen=[]
    for line in open(fn):
        t=line.split()
        if not t: continue
        v=list(map(int,t))
        cells=[v[2*i]*N+v[2*i+1] for i in range(7)]
        if any(occ[c]>=0 for c in cells): continue
        for c in cells: occ[c]=len(chosen)
        chosen.append(cells)
    return occ,chosen

def fill(occ,chosen,rng):
    cells_order=list(range(N*N))
    rng.shuffle(cells_order)
    added=0
    for c in cells_order:
        if occ[c]>=0: continue
        cands=[]
        for p in cellpl[c]:
            pl=pls[p]
            ok=True
            for cc in pl:
                if occ[cc]>=0: ok=False;break
            if ok:
                cands.append(pl)
        if not cands: continue
        best=cands[rng.randrange(len(cands))]
        for cc in best: occ[cc]=len(chosen)
        chosen.append(best); added+=1
    return added

occ0,ch0=load(sys.argv[1])
best=None;bc=0
rng=random.Random(int(sys.argv[3]))
for it in range(int(sys.argv[4])):
    occ=list(occ0); ch=list(ch0)
    fill(occ,ch,rng)
    if len(ch)>bc: bc=len(ch); best=ch
    if bc>=314: break
print("greedy fill best",bc)
with open(sys.argv[2],'w') as f:
    for cells in best:
        f.write(' '.join('%d %d'%(c//N,c%N) for c in cells)+'\n')
