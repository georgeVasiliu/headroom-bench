P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
W,H=2,7
cells=[(x,y) for y in range(H) for x in range(W)]
idx={c:i for i,c in enumerate(cells)}
pl=[]
for s in shapes:
    sw=max(p[0] for p in s)+1; sh=max(p[1] for p in s)+1
    for ox in range(W-sw+1):
        for oy in range(H-sh+1):
            m=0
            for (dx,dy) in s: m|=1<<idx[(ox+dx,oy+dy)]
            pl.append(m)
print(len(pl), sorted(set(pl)))
