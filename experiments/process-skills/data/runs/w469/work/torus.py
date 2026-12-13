P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def tile(W,H):
    N=W*H
    if N%7: return None
    pls=[]
    for s in shapes:
        w=max(a for a,b in s)+1;h=max(b for a,b in s)+1
        for dx in range(W):
            for dy in range(H):
                cells=frozenset(((x+dx)%W,(y+dy)%H) for x,y in s)
                if len(cells)==7: pls.append(cells)
    # dedupe
    pls=list(set(pls))
    idx={c:i for i,c in enumerate([(x,y) for x in range(W) for y in range(H)])}
    byc={c:[] for c in idx}
    for pi,p in enumerate(pls):
        for c in p: byc[c].append(pi)
    cov=set(); res=[]
    import sys
    sys.setrecursionlimit(10000)
    def rec():
        if len(cov)==N: return True
        best=None
        for c in byc:
            if c in cov: continue
            lst=[p for p in byc[c] if not (pls[p]&cov)]
            if not lst: return False
            if best is None or len(lst)<len(best): best=lst
            if len(best)==1: break
        for p in best:
            cov.update(pls[p]); res.append(p)
            if rec(): return True
            res.pop(); cov.difference_update(pls[p])
        return False
    if rec(): return res
    return None
for W,H in [(7,7),(7,4),(7,5),(7,6),(7,8),(7,9),(7,10),(14,7),(7,14),(7,2),(7,3)]:
    if W*H%7: continue
    r=tile(W,H)
    print(W,H,'OK' if r else 'FAIL', len(r) if r else '')
    if r and W*H<=70:
        for p in r: print(sorted(p))
