import sys
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def solve(W,H):
    pls=set()
    for s in shapes:
        w=max(x for x,y in s); h=max(y for x,y in s)
        for dx in range(W):
            for dy in range(H):
                cells=frozenset(((x+dx)%W, (y+dy)%H) for x,y in s)
                if len(cells)==7: pls.add(frozenset(cells))
    pls=[tuple(sorted(p)) for p in pls]
    NC=W*H
    idx=lambda c: c[0]*H+c[1]
    pls=[tuple(idx(c) for c in p) for p in pls]
    byc=[[] for _ in range(NC)]
    for i,p in enumerate(pls):
        for c in p: byc[c].append(i)
    covered=[False]*NC; sol=[]; nodes=[0]
    def rec(cnt):
        nodes[0]+=1
        if cnt==0: return True
        best=-1;besto=None
        for c in range(NC):
            if covered[c]: continue
            o=[i for i in byc[c] if not any(covered[x] for x in pls[i])]
            if best<0 or len(o)<len(besto):
                best=c;besto=o
                if not o: break
        if not besto: return False
        for i in besto:
            for c in pls[i]: covered[c]=True
            sol.append(i)
            if rec(cnt-7): return True
            sol.pop()
            for c in pls[i]: covered[c]=False
        return False
    ok=rec(NC)
    return ok,pls,sol,nodes[0]
for (W,H) in [(7,4),(7,7),(7,1),(7,2),(7,3),(14,7),(7,14),(7,8),(7,9),(7,10),(7,11),(7,12),(7,13),(4,7),(14,14)]:
    ok,pls,sol,n=solve(W,H)
    print(W,H,ok,"placements",len(pls),"nodes",n)
    if ok:
        print("  sol:",sol)
