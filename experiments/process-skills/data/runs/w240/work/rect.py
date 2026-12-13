import sys
from functools import lru_cache
P = ((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for (x,y) in cur]))
S=sorted(S)

def tile(W,H,limit=1):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    placements=[]
    for s in S:
        hh=max(c[1] for c in s); ww=max(c[0] for c in s)
        for oy in range(max(0,H-hh)):
            for ox in range(max(0,W-ww)):
                pl=[idx[(ox+c[0],oy+c[1])] for c in s]
                placements.append(pl)
    # exact cover DLX-ish with recursion on first uncovered cell
    from functools import lru_cache
    cover=[0]*len(cells)
    for pl in placements:
        for i in pl: cover[i]+=1
    sols=[]
    used=[0]*len(cells)
    # precompute placements per cell
    percell=[[] for _ in cells]
    for pi,pl in enumerate(placements):
        for i in pl: percell[i].append(pi)
    def rec(remaining, chosen):
        if len(sols)>=limit: return
        if remaining==0:
            sols.append(list(chosen)); return
        # find uncovered cell with fewest options
        best=None;bestopts=None
        for i in range(len(cells)):
            if not used[i]:
                opts=[p for p in percell[i] if all(not used[j] for j in placements[p])]
                if not opts: return
                if bestopts is None or len(opts)<len(bestopts):
                    best=i;bestopts=opts
                    if len(opts)==1: break
        for p in bestopts:
            for j in placements[p]: used[j]=1
            chosen.append(p)
            rec(remaining-len(placements[p]),chosen)
            chosen.pop()
            for j in placements[p]: used[j]=0
    rec(len(cells),[])
    return sols, placements, cells

for (W,H) in [(5,7),(6,7),(4,7),(7,7),(3,7),(5,5)]:
    sols,pl,cells=tile(W,H,limit=1)
    print(W,H,len(sols))
    if sols:
        for pi in sols[0]:
            print('  ',[cells[i] for i in pl[pi]])
