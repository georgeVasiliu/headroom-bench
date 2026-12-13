P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
def torus(W,H,limit=3000000):
    N=W*H
    pls=set()
    for s in shapes:
        for ox in range(W):
            for oy in range(H):
                m=frozenset(((ox+a)%W,(oy+b)%H) for a,b in s)
                if len(m)==7: pls.add(m)
    pls=[frozenset((b*W+a) for a,b in m) for m in pls]
    bycell=[[] for _ in range(N)]
    for i,m in enumerate(pls):
        for c in m: bycell[c].append(i)
    occ=[False]*N; sol=[]; cnt=[0]
    def rec():
        cnt[0]+=1
        if cnt[0]>limit: raise StopIteration
        if len(sol)==N//7: return True
        # pick cell with fewest available
        best=None;bestl=99
        for c in range(N):
            if occ[c]: continue
            l=0
            for i in bycell[c]:
                ok=True
                for d in pls[i]:
                    if occ[d]: ok=False;break
                if ok: l+=1
            if l<bestl: bestl=l;best=c
            if l==0: break
        if bestl==0: return False
        for i in bycell[best]:
            ok=True
            for d in pls[i]:
                if occ[d]: ok=False;break
            if not ok: continue
            for d in pls[i]: occ[d]=True
            sol.append(i)
            if rec(): return True
            sol.pop()
            for d in pls[i]: occ[d]=False
        return False
    try:
        r=rec()
    except StopIteration:
        return None
    return (r, len(pls))
for (W,H) in [(7,7),(7,14),(7,1),(14,14),(7,2)]:
    print(W,H,torus(W,H))
