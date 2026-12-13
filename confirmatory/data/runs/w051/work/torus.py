import sys
sys.setrecursionlimit(10000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def tile_torus(W,H,nodecap=3000000):
    n=W*H
    if n%7: return None
    bycell=[[] for _ in range(n)]
    for s in shapes:
        for ty in range(H):
            for tx in range(W):
                m=0
                for (x,y) in s:
                    m|=1<<(((ty+y)%H)*W+((tx+x)%W))
                for (x,y) in s:
                    bycell[((ty+y)%H)*W+((tx+x)%W)].append(m)
    full=(1<<n)-1
    sol=[]
    cnt=[0]
    def rec(used):
        cnt[0]+=1
        if cnt[0]>nodecap: raise RuntimeError
        if used==full: return True
        best=None;bestc=10**9;bestopts=None
        rem=full & ~used
        i=0
        r=rem
        while r:
            if r&1:
                opts=[m for m in bycell[i] if not (m&used)]
                if len(opts)<bestc:
                    bestc=len(opts);best=i;bestopts=opts
                    if bestc<=1: break
            r>>=1; i+=1
        if bestc==0: return False
        for m in bestopts:
            sol.append(m)
            if rec(used|m): return True
            sol.pop()
        return False
    try:
        ok=rec(0)
    except RuntimeError:
        return 'timeout'
    return sol if ok else None
import itertools
res=[]
for W in range(1,22):
    for H in range(1,22):
        if (W*H)%7: continue
        if W>H: continue
        r=tile_torus(W,H)
        if r=='timeout': print(W,H,'timeout')
        elif r: print(W,H,'TILED',len(r))
        else: print(W,H,'no')
