import sys, itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def solve(W,H,verbose=False):
    # torus W x H ; W*H %7 ==0
    cells=[(x,y) for y in range(H) for x in range(W)]
    pls={}
    for s in S:
        for ox in range(W):
            for oy in range(H):
                c=frozenset(((x+ox)%W,(y+oy)%H) for x,y in s)
                for p in c: pls.setdefault(p,[]).append(c)
    filled=set()
    cnt=0
    def rec():
        e=None
        for c in cells:
            if c not in filled: e=c;break
        if e is None: return []
        for p in pls.get(e,[]):
            if not (p & filled):
                filled.update(p)
                r=rec()
                if r is not None: return [p]+r
                filled.difference_update(p)
        return None
    return rec()
for W in range(1,13):
    for H in range(W,13):
        if (W*H)%7: continue
        r=solve(W,H)
        print(W,H,"TILE" if r else "FAIL")
