import sys, itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def solve(W,H):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    pls=[]
    for s in shapes:
        mx=max(x for x,y in s); my=max(y for x,y in s)
        for dx in range(W-mx):
            for dy in range(H-my):
                m=0
                for x,y in s: m|=1<<idx[(x+dx,y+dy)]
                pls.append(m)
    full=(1<<(W*H))-1
    bycell=[[] for _ in range(W*H)]
    for p in pls:
        for i in range(W*H):
            if p>>i&1: bycell[i].append(p)
    sol=[]
    def rec(cov):
        if cov==full: return True
        # lowest free cell
        i=0
        while cov>>i&1: i+=1
        for p in bycell[i]:
            if p&cov==0:
                sol.append(p)
                if rec(cov|p): return True
                sol.pop()
        return False
    ok=rec(0)
    return ok,len(pls)
for W in range(2,12):
    for H in range(2,12):
        if W*H%7: continue
        ok,n=solve(W,H)
        if ok: print("TILEABLE",W,H)
