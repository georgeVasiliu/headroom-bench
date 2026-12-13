import sys
sys.setrecursionlimit(100000)
from lib import OR
def tiling(W,H,limit_nodes=2000000):
    cells=[(x,y) for x in range(W) for y in range(H)]
    idx={c:i for i,c in enumerate(cells)}
    pl=[]
    for o in OR:
        for dx in range(W):
            for dy in range(H):
                m=0; cc=[]
                for (px,py) in o:
                    c=((px+dx)%W,(py+dy)%H); cc.append(c); m|=1<<idx[c]
                if bin(m).count('1')==7: pl.append((m,tuple(cc)))
    bycell=[[] for _ in cells]
    for m,cc in pl:
        for c in cc: bycell[idx[c]].append(m)
    full=(1<<len(cells))-1
    cnt=[0]
    def rec(cov):
        cnt[0]+=1
        if cnt[0]>limit_nodes: raise TimeoutError
        if cov==full: return []
        i=0
        while cov>>i&1: i+=1
        best=None
        for m in bycell[i]:
            if m&cov: continue
            r=rec(cov|m)
            if r is not None: return [m]+r
        return None
    try:
        r=rec(0)
    except TimeoutError:
        return "TIMEOUT",cnt[0]
    return ("TILED" if r is not None else "NO"),cnt[0]
for (W,H) in [(7,7),(7,8),(7,9),(7,10),(7,11),(7,12),(7,13),(7,14),(14,14),(7,4),(7,5),(7,6)]:
    print(W,H,tiling(W,H))
