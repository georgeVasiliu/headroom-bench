import sys
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set()
cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur))
    shapes.add(norm([(-x,y) for (x,y) in cur]))
print(len(shapes))
for s in sorted(shapes):
    print(s)
