import json
pieces=json.load(open('/work/torus714.json'))
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
def orientations():
    s=set(); cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
ORS=orientations()
P,Q=7,14
lifted=[]
for pc in pieces:
    target=set((x%P,y%Q) for (x,y) in pc)
    found=None
    for sh in ORS:
        for dx in range(P):
            for dy in range(Q):
                s=set(((x+dx)%P,(y+dy)%Q) for (x,y) in sh)
                if s==target:
                    found=[(x+dx,y+dy) for (x,y) in sh]; break
            if found: break
        if found: break
    assert found, pc
    lifted.append(found)
# verify: these 14 lifted pieces + translations (7a,14b) tile the plane region
occ={}
for a in range(-4,12):
    for b in range(-4,8):
        for pc in lifted:
            for (x,y) in pc:
                k=(x+P*a,y+Q*b)
                assert k not in occ, ("overlap",k)
                occ[k]=1
# check a 47x47 window fully covered
for x in range(0,47):
    for y in range(0,47):
        assert (x,y) in occ, ("hole",x,y)
print("periodic tiling valid; pieces lifted:",len(lifted))
json.dump(lifted,open('/work/planepat.json','w'))
