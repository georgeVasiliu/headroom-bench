P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
def uv(c): return ((c[0]+c[1])//2,(c[0]-c[1])//2)
def pq(c): return ((c[0]+c[1]-1)//2,(c[0]-c[1]-1)//2)
for s in sorted(shapes):
    E=[uv(c) for c in s if (c[0]+c[1])%2==0]
    O=[pq(c) for c in s if (c[0]+c[1])%2==1]
    # normalize E to origin min
    mE=(min(e[0] for e in E),min(e[1] for e in E))
    En=tuple(sorted((e[0]-mE[0],e[1]-mE[1]) for e in E))
    On=tuple(sorted((o[0]-mE[0],o[1]-mE[1]) for o in O))
    print(En,On)
