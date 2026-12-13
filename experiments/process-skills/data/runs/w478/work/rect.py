import sys
PIECE=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
def orient():
    s=set(); cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
S=orient()
print(len(S))
for s in S: print(s)
