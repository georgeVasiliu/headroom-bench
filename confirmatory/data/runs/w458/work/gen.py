import itertools, json
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
print(len(shapes))
for s in shapes: print(s)
N=47
placements=[]
for s in shapes:
    w=max(x for x,y in s)+1; h=max(y for x,y in s)+1
    for dx in range(N-w+1):
        for dy in range(N-h+1):
            cells=tuple((x+dx)*N+(y+dy) for x,y in s)
            placements.append(cells)
print("placements",len(placements))
json.dump([[list(c) for c in placements]],open('place.json','w'))
