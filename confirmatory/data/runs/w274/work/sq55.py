import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        for v in (cur,[(-x,y) for x,y in cur]):
            mx=min(c[0] for c in v); my=min(c[1] for c in v)
            s.add(tuple(sorted((x-mx,y-my) for x,y in v)))
    return sorted(s)
OR=orients()
W=H=5
cells=[(x,y) for y in range(H) for x in range(W)]
idx={c:i for i,c in enumerate(cells)}
pls=[]
for o in OR:
    w=max(c[0] for c in o); h=max(c[1] for c in o)
    for dx in range(W-w):
        for dy in range(H-h):
            pls.append(tuple(idx[(x+dx,y+dy)] for x,y in o))
pls=list(set(pls))
print(len(pls))
sols=[]
for comb in itertools.combinations(range(len(pls)),3):
    s=set()
    ok=True
    for i in comb:
        for c in pls[i]:
            if c in s: ok=False;break
            s.add(c)
        if not ok: break
    if ok: sols.append(comb)
print(len(sols))
for c in sols[:5]:
    grid=[['.']*W for _ in range(H)]
    for k,i in enumerate(c):
        for cc in pls[i]:
            grid[cc//W][cc%W]='abc'[k]
    for r in grid: print(''.join(r))
    print()
