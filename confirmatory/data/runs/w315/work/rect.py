import sys
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def placements(W,H):
    out=[]
    for s in shapes:
        w=max(x for x,y in s); h=max(y for x,y in s)
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                out.append(tuple(sorted((x+dx)*H+(y+dy) for x,y in s)))
    return out
def tile(W,H,limit=1):
    cells=W*H
    pls=placements(W,H)
    byc=[[] for _ in range(cells)]
    for i,p in enumerate(pls):
        for c in p: byc[c].append(i)
    sol=[]
    covered=[False]*cells
    res=[]
    def rec(cnt):
        if cnt==0:
            res.append(list(sol)); return len(res)>=limit
        # choose uncovered cell with fewest options
        best=-1;besto=None
        for c in range(cells):
            if covered[c]: continue
            o=[i for i in byc[c] if not any(covered[x] for x in pls[i])]
            if best<0 or len(o)<len(besto):
                best=c;besto=o
                if len(o)==0: break
        if not besto: return False
        for i in besto:
            for c in pls[i]: covered[c]=True
            sol.append(i)
            if rec(cnt-7): return True
            sol.pop()
            for c in pls[i]: covered[c]=False
        return False
    ok=rec(cells)
    return ok,res,pls
for W in range(1,22):
    for H in range(W,22):
        if W*H%7: continue
        ok,res,pls=tile(W,H)
        if ok: print(W,H)
