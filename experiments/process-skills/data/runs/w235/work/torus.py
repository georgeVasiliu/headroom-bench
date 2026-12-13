import sys
sys.setrecursionlimit(100000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def solve(W,H,tlim=10):
    import time
    t0=time.time()
    n=W*H
    pls=set()
    for s in shapes:
        for dx in range(W):
            for dy in range(H):
                cells=frozenset(((x+dx)%W,(y+dy)%H) for x,y in s)
                if len(cells)==7: pls.add(cells)
    pls=sorted(pls)
    idx={}
    cells=[(x,y) for y in range(H) for x in range(W)]
    for i,c in enumerate(cells): idx[c]=i
    masks=[sum(1<<idx[c] for c in p) for p in pls]
    bycell=[[] for _ in range(n)]
    for m in masks:
        for i in range(n):
            if m>>i&1: bycell[i].append(m)
    full=(1<<n)-1
    sol=[]
    cnt=[0]
    def rec(cov):
        cnt[0]+=1
        if cnt[0]%100000==0 and time.time()-t0>tlim: raise TimeoutError
        if cov==full: return True
        i=0
        while cov>>i&1: i+=1
        for m in bycell[i]:
            if m&cov==0:
                sol.append(m)
                if rec(cov|m): return True
                sol.pop()
        return False
    try:
        ok=rec(0)
    except TimeoutError:
        return None,cnt[0]
    return ok,cnt[0]
for W,H in [(7,7),(7,4),(4,7),(7,8),(8,7),(7,14),(14,7),(7,5),(5,7),(7,6),(6,7),(7,9),(9,7),(7,10),(10,7),(7,11),(11,7),(7,12),(12,7),(7,13),(13,7),(14,14),(21,7),(7,21)]:
    ok,c=solve(W,H,5)
    print(W,H,ok,c)
