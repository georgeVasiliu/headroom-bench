P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
t=[(3,0,0),(3,4,12),(7,4,13),(7,0,1),(3,3,2),(7,3,3),(3,6,4),(7,6,5),(3,2,6),(7,2,7),(3,5,8),(7,5,9),(3,1,10),(7,1,11)]
best=None
for a in range(7):
  for b in range(14):
    cells=[]
    for si,ox,oy in t:
        for i in range(-1,8):
            for j in range(-1,4):
                X=ox+a+7*i; Y=oy+b+14*j
                pc=[(x+X,y+Y) for x,y in shapes[si]]
                if all(0<=x<47 and 0<=y<47 for x,y in pc):
                    cells.append(pc)
    # dedupe
    s=set(tuple(sorted(pc)) for pc in cells)
    if best is None or len(s)>best[0]: best=(len(s),a,b)
    if a==0 and b==0: print("offset 0,0 ->",len(s))
print("best",best)
