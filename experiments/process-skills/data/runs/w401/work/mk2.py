NX,NY,NZ=7,8,9
path=[]
for z in range(NZ):
    rows=range(NY-1) if True else None   # y=0..6
    if z%2==0:
        for y in rows:
            xs=range(NX-1) if y%2==0 else range(NX-2,-1,-1)
            for x in xs: path.append((x,y,z))
    else:
        for y in reversed(list(rows)):
            xs=range(NX-1) if (6-y)%2==0 else range(NX-2,-1,-1)
            for x in xs: path.append((x,y,z))
with open('solution.txt','w') as f:
    for v in path: f.write("%d %d %d\n"%v)
print(len(path))
