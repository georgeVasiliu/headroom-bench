import sys, itertools
sys.setrecursionlimit(10000)
from lib import OR

def placements(W,H,cells):
    cs=set(cells)
    idx={c:i for i,c in enumerate(sorted(cells))}
    pl=[]
    for o in OR:
        w=max(p[0] for p in o)+1; h=max(p[1] for p in o)+1
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                cc=[(p[0]+dx,p[1]+dy) for p in o]
                if all(c in cs for c in cc):
                    m=0
                    for c in cc: m|=1<<idx[c]
                    pl.append((m,tuple(cc)))
    return sorted(cells), idx, pl

def solve(cells, W, H, find_all=False, limit=1):
    order,idx,pl=sorted(cells),None,None
    order,idx,pl=placements(W,H,cells)
    bycell=[[] for _ in order]
    for m,cc in pl:
        for c in cc: bycell[idx[c]].append(m)
    full=(1<<len(order))-1
    sols=[]
    def rec(covered, chosen):
        if len(sols)>=limit: return
        if covered==full:
            sols.append(list(chosen)); return
        # lowest uncovered
        i=0
        while covered>>i&1: i+=1
        for m in bycell[i]:
            if m & covered: continue
            chosen.append(m)
            rec(covered|m, chosen)
            chosen.pop()
            if len(sols)>=limit: return
    rec(0,[])
    return sols, order, pl

def rect(W,H):
    return [(x,y) for x in range(W) for y in range(H)]

if __name__=="__main__":
    for (W,H) in [(7,5),(5,7),(7,7),(7,3),(7,4),(14,5),(7,10),(9,7),(7,6),(11,7),(13,7),(8,7),(7,8),(21,5),(14,7),(4,7)]:
        s,order,pl=solve(rect(W,H),W,H,limit=1)
        print(W,H,"tileable" if s else "NO", len(pl))
