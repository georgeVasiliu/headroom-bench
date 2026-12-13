P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur))
    shapes.add(norm([(-x,y) for x,y in cur]))
print(len(shapes))
for s in sorted(shapes): print(s)
N=47
plc=set()
for s in shapes:
    w=max(x for x,y in s); h=max(y for x,y in s)
    for dx in range(N-w):
        for dy in range(N-h):
            plc.add(tuple(sorted((x+dx,y+dy) for x,y in s)))
print("placements",len(plc))
