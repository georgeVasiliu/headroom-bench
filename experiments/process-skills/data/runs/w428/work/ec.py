import sys
from functools import lru_cache
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cs):
    mx=min(c[0] for c in cs); my=min(c[1] for c in cs)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cs))
sh=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    sh.add(norm(cur)); sh.add(norm([(-x,y) for (x,y) in cur]))
sh=sorted(sh)
def solve(W,H,limit=None):
    cells=[(x,y) for x in range(W) for y in range(H)]
    idx={c:i for i,c in enumerate(cells)}
    pls=[]
    for s in sh:
        mx=max(c[0] for c in s); my=max(c[1] for c in s)
        for tx in range(W-mx):
            for ty in range(H-my):
                cs=frozenset(idx[(tx+a,ty+b)] for a,b in s)
                pls.append(cs)
    bycell=[[] for _ in cells]
    for i,p in enumerate(pls):
        for c in p: bycell[c].append(i)
    full=len(cells)
    best=[-1,None]
    def rec(covered,used):
        if len(covered)==full:
            if len(used)>best[0]: best[0]=len(used); best[1]=list(used)
            return True
        # pick uncovered cell with fewest options
        bc=None;bo=None
        for c in range(full):
            if c in covered: continue
            opts=[i for i in bycell[c] if not (pls[i]&covered)]
            if bo is None or len(opts)<len(bo):
                bc=c;bo=opts
                if not opts: break
        if not bo: return False
        for i in bo:
            used.append(i)
            if rec(covered|pls[i],used): pass
            used.pop()
        return False
    rec(frozenset(),[])
    return best[0],len(cells),len(pls)
for (w,h) in [(7,7),(7,4),(4,7),(7,8),(8,7),(7,14),(14,7),(6,7),(7,6),(7,5)]:
    if w*h%7: continue
    b= solve(w,h)
    print(w,h,"pieces",b[0],"of",(w*h)//7,"placements",b[2])
