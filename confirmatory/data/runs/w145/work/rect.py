import sys,time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cs):
    mx=min(c[0] for c in cs); my=min(c[1] for c in cs)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cs))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
def solve(W,H,tlimit=2.0,nodecap=400000):
    t0=time.time()
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:k for k,c in enumerate(cells)}
    pl=[]
    for s in shapes:
        w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
        for tx in range(W-w+1):
            for ty in range(H-h+1):
                pl.append(sorted(idx[(x+tx,y+ty)] for (x,y) in s))
    byc=[[] for _ in cells]
    for k,s in enumerate(pl):
        for c in s: byc[c].append(k)
    used=[False]*len(cells); sol=[]; nodes=[0]
    def dfs():
        nodes[0]+=1
        if nodes[0]>nodecap or (nodes[0]%5000==0 and time.time()-t0>tlimit): raise TimeoutError
        best=-1;bestl=None
        for c in range(len(cells)):
            if used[c]: continue
            lst=[k for k in byc[c] if not any(used[x] for x in pl[k])]
            if not lst: return False
            if bestl is None or len(lst)<len(bestl):
                best=c;bestl=lst
                if len(lst)==1: break
        if best==-1: return True
        for k in bestl:
            for x in pl[k]: used[x]=True
            sol.append(k)
            if dfs(): return True
            sol.pop()
            for x in pl[k]: used[x]=False
        return False
    try:
        ok=dfs()
    except TimeoutError:
        return 'TIMEOUT',None,nodes[0]
    return ok,([ [cells[i] for i in pl[k]] for k in sol] if ok else None),nodes[0]
for (W,H) in [(4,7),(5,7),(6,7),(7,7),(7,8),(7,9),(7,10),(7,11),(7,12),(7,13),(7,14)]:
    ok,sol,n=solve(W,H)
    print(W,H,ok,n,flush=True)
    if ok and (W,H) in [(5,7),(7,14)]:
        print('SOL',W,H,sol,flush=True)
