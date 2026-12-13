P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
W=H=47
pls=[]
for s in shapes:
    mx=max(x for x,y in s); my=max(y for x,y in s)
    for dx in range(W-mx):
        for dy in range(H-my):
            pls.append(frozenset((x+dx,y+dy) for x,y in s))
print("npl",len(pls))
bycell={}
for p in pls:
    for c in p: bycell.setdefault(c,[]).append(p)
# placements covering corner (0,0)
for p in bycell[(0,0)]:
    blocked=set()
    blocked=set(p)
    # cells that are within bbox expanded by piece extents? check all cells whose candidate placements all intersect p
    dead=[]
    for c in bycell:
        if c in blocked: continue
        if all(q & blocked for q in bycell[c]):
            dead.append(c)
    print(sorted(p), "dead:",sorted(dead)[:6])
