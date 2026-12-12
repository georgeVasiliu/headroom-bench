P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
W,H=7,14
n=W*H
pls=set()
for s in shapes:
    for dx in range(W):
        for dy in range(H):
            cells=frozenset(((x+dx)%W,(y+dy)%H) for x,y in s)
            if len(cells)==7: pls.add(cells)
pls=sorted(pls)
cells=[(x,y) for y in range(H) for x in range(W)]
idx={c:i for i,c in enumerate(cells)}
masks=[sum(1<<idx[c] for c in p) for p in pls]
bycell=[[] for _ in range(n)]
for k,m in enumerate(masks):
    for i in range(n):
        if m>>i&1: bycell[i].append(m)
full=(1<<n)-1
sol=[]
def rec(cov):
    if cov==full: return True
    i=0
    while cov>>i&1: i+=1
    for m in bycell[i]:
        if m&cov==0:
            sol.append(m)
            if rec(cov|m): return True
            sol.pop()
    return False
rec(0)
grid=[['.']*W for _ in range(H)]
for k,m in enumerate(sol):
    ch="0123456789abcdef"[k]
    for i in range(n):
        if m>>i&1:
            x,y=cells[i]; grid[y][x]=ch
print("\n".join("".join(r) for r in grid))
