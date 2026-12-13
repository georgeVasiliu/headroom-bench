import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cs):
    mx=min(c[0] for c in cs); my=min(c[1] for c in cs)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cs))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
def solve(p,q,tlimit=5.0):
    import time
    t0=time.time()
    # placements on torus: for each shape, translations mod p,q (all p*q, even if shape bbox > p)
    pls=set()
    for s in shapes:
        for tx in range(p):
            for ty in range(q):
                cells=frozenset(((x+tx)%p,(y+ty)%q) for (x,y) in s)
                if len(cells)==7: pls.add(cells)
    pls=sorted(pls)
    cells=[(i,j) for i in range(p) for j in range(q)]
    idx={c:k for k,c in enumerate(cells)}
    pl=[sorted(idx[c] for c in s) for s in pls]
    byc=[[] for _ in cells]
    for k,s in enumerate(pl):
        for c in s: byc[c].append(k)
    used=[False]*len(cells)
    sol=[]
    nodes=[0]
    def dfs():
        nodes[0]+=1
        if nodes[0]%200000==0 and time.time()-t0>tlimit: raise TimeoutError
        # pick uncovered cell with fewest options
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
        return None,nodes[0]
    return ok,nodes[0]
res={}
for p in range(2,26):
    for q in range(p,26):
        if (p*q)%7: continue
        ok,n=solve(p,q,3.0)
        print(p,q,ok,n,flush=True)
