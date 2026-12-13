base=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set(); cur=base
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
P=7;Q=14
torus=[set() for _ in range(14)]
for i,line in enumerate(open('torus7x14.txt')):
    v=list(map(int,line.split()))
    torus[i]={(v[2*k]%P,v[2*k+1]%Q) for k in range(7)}
torus=[t for t in torus if t]
# find plane placements whose cells mod (P,Q) equal a torus piece
plane=[]
for s in shapes:
    for dx in range(P):
        for dy in range(Q):
            cells=[(p[0]+dx,p[1]+dy) for p in s]
            key={(x%P,y%Q) for x,y in cells}
            if key in torus:
                plane.append(cells)
print("plane placements in fundamental domain:",len(plane))
assert len(plane)==len(torus)
N=47
best=None
for px in range(P):
    for py in range(Q):
        pieces=[]
        for cells in plane:
            for i in range(-1,8):
                for j in range(-1,5):
                    cs=[(x+P*i+px,y+Q*j+py) for x,y in cells]
                    if all(0<=x<N and 0<=y<N for x,y in cs):
                        pieces.append(cs)
        if best is None or len(pieces)>len(best):
            best=pieces
            print("phase",px,py,"count",len(pieces))
with open('periodic.txt','w') as f:
    for cs in best:
        f.write(' '.join('%d %d'%(x,y) for x,y in cs)+'\n')
# check overlap
allc=set()
for cs in best:
    for c in cs:
        assert c not in allc, c
        allc.add(c)
print("pieces",len(best),"cells",len(allc),"free",N*N-len(allc))
