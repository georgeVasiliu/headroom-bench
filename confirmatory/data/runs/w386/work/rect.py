import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    S=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
    return [sorted(s) for s in S]
O=orients()
def solve(W,H,maxt=10**9):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    n=len(cells)
    if n%7: return None
    cov=[None]*n
    # placements per cell
    pls=[]
    for o in O:
        w=max(x for x,y in o); h=max(y for x,y in o)
        for dx in range(W-w):
            for dy in range(H-h):
                pls.append([(x+dx,y+dy) for x,y in o])
    at=[[] for _ in range(n)]
    for pi,pl in enumerate(pls):
        for c in pl:
            at[idx[c]].append(pi)
    covered=[False]*n
    res=[]
    def dfs():
        i=0
        while i<n and covered[i]: i+=1
        if i==n: return True
        for pi in at[i]:
            pl=pls[pi]
            if any(covered[idx[c]] for c in pl): continue
            for c in pl: covered[idx[c]]=True
            res.append(pl)
            if dfs(): return True
            res.pop()
            for c in pl: covered[idx[c]]=False
        return False
    if dfs(): return res
    return None
import time
for W,H in [(7,7),(4,7),(7,4),(2,7),(7,2),(14,2),(3,7),(7,3),(5,7),(7,5),(6,7),(7,6),(7,8),(8,7),(7,9),(7,10),(7,11),(7,12),(7,14),(5,14),(14,5),(4,14),(14,4),(6,14),(14,6),(10,7),(7,13),(13,7)]:
    if W*H%7: continue
    t=time.time()
    r=solve(W,H)
    print(W,H,"OK" if r else "no", round(time.time()-t,2))
    sys.stdout.flush()
