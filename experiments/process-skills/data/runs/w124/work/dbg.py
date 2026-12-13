P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
W=H=7
percell={}
for s in shapes:
    w=max(x for x,y in s)+1; h=max(y for x,y in s)+1
    for dx in range(W-w+1):
        for dy in range(H-h+1):
            cells=tuple((x+dx,y+dy) for x,y in s)
            for c in cells:
                percell.setdefault(c,[]).append(cells)
print("placements covering (0,0):",len(percell[(0,0)]))
print("placements covering (0,4):",len(percell[(0,4)]))
for s in shapes:
    w=max(x for x,y in s)+1; h=max(y for x,y in s)+1
    print(w,h,s)
