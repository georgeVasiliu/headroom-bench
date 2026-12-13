P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def shapes():
    out=set(); cur=P
    for r in range(4):
        for f in (0,1):
            s=[(-x if f else x,y) for (x,y) in cur]
            mx=min(a for a,b in s); my=min(b for a,b in s)
            out.add(tuple(sorted((a-mx,b-my) for a,b in s)))
        cur=[(y,-x) for (x,y) in cur]
    return sorted(out)
SH=shapes()
W,H=7,14
pls=set()
for s in SH:
    for dy in range(H):
        for dx in range(W):
            cells=tuple(sorted((((x+dx)%W)*H+((y+dy)%H)) for x,y in s))
            if len(set(cells))==7: pls.add(cells)
pls=[list(p) for p in sorted(pls)]
cellpl=[[] for _ in range(W*H)]
for i,p in enumerate(pls):
    for c in p: cellpl[c].append(i)
used=[False]*(W*H); chosen=[]
def dfs():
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
assert dfs()
pcs=[[(c//H,c%H) for c in pls[i]] for i in chosen]
print("tiling 7x14:")
for p in pcs:
    print(" ".join("%d,%d"%c for c in sorted(p)))
# wrapping pieces count
wrap=sum(1 for p in pcs if max(c[0] for c in p)-min(c[0] for c in p)>=7 or max(c[1] for c in p)-min(c[1] for c in p)>=14)
print("wrapping:",wrap)
open('/tmp/tiling714.txt','w').write(repr(pcs))
