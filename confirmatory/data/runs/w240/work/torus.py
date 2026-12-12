exec(open('rect.py').read().split('def tile')[0])
def torus(W,H,limit=1):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    placements=[]
    for s in S:
        for oy in range(H):
            for ox in range(W):
                pl=set()
                ok=True
                for c in s:
                    xx=(ox+c[0])%W; yy=(oy+c[1])%H
                    i=idx[(xx,yy)]
                    if i in pl: ok=False;break
                    pl.add(i)
                if ok and len(pl)==7: placements.append(sorted(pl))
    placements=list({tuple(p) for p in placements})
    used=[0]*len(cells); percell=[[] for _ in cells]
    for pi,pl in enumerate(placements):
        for i in pl: percell[i].append(pi)
    sols=[]
    def rec(remaining,chosen):
        if len(sols)>=limit: return
        if remaining==0: sols.append(list(chosen)); return
        bestopts=None
        for i in range(len(cells)):
            if not used[i]:
                opts=[p for p in percell[i] if all(not used[j] for j in placements[p])]
                if not opts: return
                if bestopts is None or len(opts)<len(bestopts):
                    bestopts=opts
                    if len(opts)==1: break
        for p in bestopts:
            for j in placements[p]: used[j]=1
            chosen.append(p); rec(remaining-7,chosen); chosen.pop()
            for j in placements[p]: used[j]=0
    rec(len(cells),[])
    return sols,placements,cells
found=[]
for W in range(3,22):
    for H in range(W,22):
        if (W*H)%7: continue
        sols,pl,cells=torus(W,H,limit=1)
        if sols: found.append((W,H))
print(found[:20])
