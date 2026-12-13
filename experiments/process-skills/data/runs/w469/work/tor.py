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
    N=W*H; pls=[]
    for s in shapes:
        w=max(a for a,b in s)+1;h=max(b for a,b in s)+1
        for dx in range(W):
            for dy in range(H):
                cells=frozenset(((x+dx)%W,(y+dy)%H) for x,y in s)
                if len(cells)==7: pls.append(cells)
    pls=sorted(set(pls),key=lambda s:sorted(s))
    byc={(x,y):[] for x in range(W) for y in range(H)}
    for pi,p in enumerate(pls):
        for c in p: byc[c].append(pi)
    cov=set(); res=[]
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
    return [pls[i] for i in res] if rec() else None
r=tile(14,7)
grid=[['.']*14 for _ in range(7)]
for i,p in enumerate(r):
    for (x,y) in p: grid[y][x]="0123456789abcdef"[i]
for row in grid: print(''.join(row))
for p in r: print(sorted(p))
