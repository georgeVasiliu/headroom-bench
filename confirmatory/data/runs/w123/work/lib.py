import itertools, sys

P = ((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))

def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((x-mx,y-my) for x,y in cells))

def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return sorted(s)

OR = orients()
print(len(OR))
for o in OR: print(o)
