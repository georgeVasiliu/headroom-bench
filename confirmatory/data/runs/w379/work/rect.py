import sys
sys.setrecursionlimit(10000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
S=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def tile(W,H,limit_time=None):
    import time
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    N=W*H
    full=(1<<N)-1
    bycell=[[] for _ in range(N)]
    pls=[]
    for s in S:
        w=max(a for a,b in s)+1; h=max(b for a,b in s)+1
        for oy in range(H-h+1):
            for ox in range(W-w+1):
                m=0
                for (a,b) in s:
                    m|=1<<idx[(a+ox,b+oy)]
                pls.append(m)
    pls=sorted(set(pls))
    for m in pls:
        for i in range(N):
            if m>>i&1: bycell[i].append(m)
    bycell=[sorted(l) for l in bycell]
    res=[]
    def dfs(cov):
        if cov==full:
            return True
        # first uncovered
        i=0
        while cov>>i&1: i+=1
        for m in bycell[i]:
            if m&cov==0:
                if dfs(cov|m):
                    res.append(m); return True
        return False
    ok=dfs(0)
    return ok
import time
for a in range(2,15):
    for b in range(a,15):
        if (a*b)%7: continue
        t=time.time()
        ok=tile(a,b)
        print(a,b,ok,round(time.time()-t,2),flush=True)
