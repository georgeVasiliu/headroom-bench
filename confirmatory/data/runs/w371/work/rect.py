import sys,time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return [list(o) for o in s]
O=orients()
def solve(W,H,limit=1,node_limit=2000000):
    N=W*H
    if N%7: return None,0
    pls=set()
    for o in O:
        mw=max(x for x,y in o); mh=max(y for x,y in o)
        for dx in range(W-mw):
            for dy in range(H-mh):
                pls.add(tuple(sorted((x+dx)*H+(y+dy) for x,y in o)))
    pl=[list(p) for p in pls]
    bycell=[[] for _ in range(N)]
    for i,p in enumerate(pl):
        for c in p: bycell[c].append(i)
    used=[False]*N; cnt=[0]
    def rec(rem,cur):
        if not rem: return True
        cnt[0]+=1
        if cnt[0]>node_limit: return False
        best=None;bl=None
        for c in rem:
            l=[i for i in bycell[c] if not any(used[x] for x in pl[i])]
            if bl is None or len(l)<bl:
                bl=len(l);best=c
                if bl==0: return False
        for i in bycell[best]:
            p=pl[i]
            if any(used[x] for x in p): continue
            for x in p: used[x]=True
            cur.append(p)
            if rec([c for c in rem if c not in p],cur): return True
            cur.pop()
            for x in p: used[x]=False
        return False
    ok=rec(list(range(N)),[])
    return ok,cnt[0]
for W,H in [(14,7),(14,14),(21,14),(28,14),(35,14),(42,14),(47,14),(47,21),(47,28),(47,35),(47,42),(5,7),(5,14),(5,21),(5,42),(47,5),(7,14),(21,7)]:
    t=time.time(); ok,n=solve(W,H); print(W,H,ok,n,round(time.time()-t,2)); sys.stdout.flush()
