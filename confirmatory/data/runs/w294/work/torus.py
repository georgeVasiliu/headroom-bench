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

def solve(W,H,tlim=10):
    cells=[(x,y) for y in range(H) for x in range(W)]
    n=len(cells); idx={c:i for i,c in enumerate(cells)}
    plcs=set()
    for s in shapes:
        for dx in range(W):
            for dy in range(H):
                plcs.add(tuple(sorted(idx[((x+dx)%W,(y+dy)%H)] for x,y in s)))
    plcs=list(plcs)
    colrows=[[] for _ in range(n)]
    for pi,p in enumerate(plcs):
        for c in p: colrows[c].append(pi)
    covered=[False]*n; sol=[]
    import time
    t0=time.time()
    nodes=[0]
    def rec():
        nodes[0]+=1
        if nodes[0]%200000==0 and time.time()-t0>tlim: raise TimeoutError
        best=-1;bo=10**9
        for c in range(n):
            if not covered[c]:
                o=[pi for pi in colrows[c] if not any(covered[x] for x in plcs[pi])]
                if len(o)<bo: bo=len(o);best=c
                if bo<=1: break
        if best==-1: return True
        if bo==0: return False
        o=[pi for pi in colrows[best] if not any(covered[x] for x in plcs[pi])]
        for pi in o:
            for x in plcs[pi]: covered[x]=True
            sol.append(pi)
            if rec(): return True
            sol.pop()
            for x in plcs[pi]: covered[x]=False
        return False
    try:
        ok=rec()
    except TimeoutError:
        return None,None
    return ok,sol

for (W,H) in [(7,7),(7,4),(4,7),(7,8),(8,7),(7,9),(9,7),(7,10),(10,7),(7,11),(7,13),(7,14),(14,7),(2,7),(7,2),(3,7),(7,3),(5,7),(7,5),(6,7),(7,6),(7,12),(7,15),(7,16),(7,17),(7,18),(7,19),(7,20),(7,21)]:
    if W*H%7: continue
    ok,sol=solve(W,H,5)
    print(W,H,ok,len(sol) if sol else '-')
    sys.stdout.flush()
