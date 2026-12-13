P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
print(len(shapes))
for s in sorted(shapes): print(s)
N=47
pl=[]
for s in shapes:
    w=max(c[0] for c in s); h=max(c[1] for c in s)
    for dx in range(N-w):
        for dy in range(N-h):
            pl.append(tuple(sorted((c[0]+dx,c[1]+dy) for c in s)))
pl=sorted(set(pl))
print("placements",len(pl))
import json
json.dump(pl,open('placements.json','w'))
