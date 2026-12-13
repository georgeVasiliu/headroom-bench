import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
S=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def torus(W,H):
    n=W*H
    if n%7: return None
    rows=set()
    for s in S:
        for dx in range(W):
            for dy in range(H):
                m=frozenset(((x+dx)%W,(y+dy)%H) for x,y in s)
                if len(m)==7: rows.add(m)
    rows=[sorted(y*W+x for (x,y) in r) for r in rows]
    cellrows=[[] for _ in range(n)]
    for i,r in enumerate(rows):
        for c in r: cellrows[c].append(i)
    full=set(range(n)); res=[]
    def rec(unc, chosen):
        if not unc: return list(chosen)
        # min column
        c=min(unc, key=lambda cc: sum(1 for i in cellrows[cc] if all(p in unc for p in rows[i])))
        opts=[i for i in cellrows[c] if all(p in unc for p in rows[i])]
        if not opts: return None
        for i in opts:
            r=rec(unc-set(rows[i]), chosen+[i])
            if r is not None: return r
        return None
    return rec(full,[])
for (W,H) in [(7,7),(7,14),(14,14),(7,21),(7,4),(7,2),(14,7),(21,7),(5,7),(7,5),(35,5),(5,35)]:
    r=torus(W,H)
    print(W,H,"YES" if r else "NO", len(r) if r else "")
