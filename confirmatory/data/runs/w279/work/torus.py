import sys, itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def shapes():
    out=set(); cur=P
    for r in range(4):
        for f in (0,1):
            s=[]
            for (x,y) in cur:
                if f: x=-x
                s.append((x,y))
            mx=min(a for a,b in s); my=min(b for a,b in s)
            out.add(tuple(sorted((a-mx,b-my) for a,b in s)))
        cur=[(y,-x) for (x,y) in cur]
    return sorted(out)
SH=shapes()
def solve(W,H):
    # torus placements
    pls=set()
    for s in SH:
        for dy in range(H):
            for dx in range(W):
                cells=frozenset((((x+dx)%W)*H+((y+dy)%H)) for x,y in s)
                if len(cells)==7: pls.add(cells)
    pls=[sorted(p) for p in pls]
    cellpl=[[] for _ in range(W*H)]
    for i,p in enumerate(pls):
        for c in p: cellpl[c].append(i)
    for c in range(W*H):
        if not cellpl[c]: return None
    used=[False]*(W*H); chosen=[]
    def dfs():
        # pick uncovered cell with fewest options
        bestc=-1;bestn=10**9;bestl=None
        for c in range(W*H):
            if used[c]: continue
            l=[i for i in cellpl[c] if all(not used[x] for x in pls[i])]
            if len(l)<bestn: bestn=len(l);bestc=c;bestl=l
            if bestn==0: return False
            if bestn==1: break
        if bestc<0: return True
        for i in bestl:
            for x in pls[i]: used[x]=True
            chosen.append(i)
            if dfs(): return True
            chosen.pop()
            for x in pls[i]: used[x]=False
        return False
    ok=dfs()
    return [pls[i] for i in chosen] if ok else None
for (W,H) in [(7,7),(7,14),(14,14),(7,21),(14,21),(21,21),(7,28),(14,28),(28,28),(7,35),(21,35),(35,35)]:
    r=solve(W,H)
    print(W,H,"TILING" if r else "no", (len(r) if r else 0), flush=True)
