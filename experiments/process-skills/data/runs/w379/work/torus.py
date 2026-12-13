import sys,time
sys.setrecursionlimit(100000)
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
def tile(W,H):
    N=W*H
    full=(1<<N)-1
    pls=set()
    for s in S:
        for oy in range(H):
            for ox in range(W):
                m=0
                for (a,b) in s:
                    m|=1<<(((b+oy)%H)*W+((a+ox)%W))
                pls.add(m)
    pls=sorted(pls)
    bycell=[[] for _ in range(N)]
    for m in pls:
        for i in range(N):
            if m>>i&1: bycell[i].append(m)
    bycell=[sorted(l,key=lambda m:bin(m).count('1')) for l in bycell]
    res=[]
    def dfs(cov):
        if cov==full: return True
        i=0
        while cov>>i&1: i+=1
        for m in bycell[i]:
            if m&cov==0:
                if dfs(cov|m):
                    res.append(m); return True
        return False
    ok=dfs(0)
    return ok,res
for (W,H) in [(7,7),(7,4),(14,2),(7,3),(7,5),(7,6),(14,7),(21,7),(8,7),(7,2)]:
    t=time.time(); ok,r=tile(W,H); print(W,H,ok,len(r),round(time.time()-t,2),flush=True)
    if ok:
        print(r)
