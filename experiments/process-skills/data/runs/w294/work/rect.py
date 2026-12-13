import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))

def tile(W,H,limit=1):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    plcs=[]
    for s in shapes:
        w=max(x for x,y in s); h=max(y for x,y in s)
        for dx in range(W-w):
            for dy in range(H-h):
                plcs.append(tuple(idx[(x+dx,y+dy)] for x,y in s))
    n=len(cells)
    colrows=[[] for _ in range(n)]
    for pi,p in enumerate(plcs):
        for c in p: colrows[c].append(pi)
    covered=[False]*n
    sol=[]
    def rec():
        # find uncovered cell with fewest options
        best=-1;bo=10**9
        for c in range(n):
            if not covered[c]:
                o=[pi for pi in colrows[c] if not any(covered[x] for x in plcs[pi])]
                if len(o)<bo: bo=len(o);best=c
                if bo==0: return False
        if best==-1:
            return True
        o=[pi for pi in colrows[best] if not any(covered[x] for x in plcs[pi])]
        for pi in o:
            for x in plcs[pi]: covered[x]=True
            sol.append(pi)
            if rec(): return True
            sol.pop()
            for x in plcs[pi]: covered[x]=False
        return False
    ok=rec()
    return ok,sol,plcs

for (W,H) in [(2,7),(7,2),(3,7),(7,3),(4,7),(7,4),(5,7),(7,5),(6,7),(7,6),(7,7),(4,14),(7,8),(7,9),(8,7),(9,7),(7,10),(10,7),(7,11),(7,12),(7,13),(7,14),(14,7),(8,14),(14,8),(4,21),(21,4)]:
    if W*H%7: continue
    ok,sol,plcs=tile(W,H)
    print(W,H,ok,len(sol) if ok else '-')
    sys.stdout.flush()
