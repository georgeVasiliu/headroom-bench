NX,NY,NZ=7,8,9
path=[]
for z in range(NZ):
    if z%2==0:
        # start (0,0) end (0,7): rows 0..7, even rows L->R, odd rows R->L
        ys=range(NY)
        for y in ys:
            xs=range(NX) if y%2==0 else range(NX-1,-1,-1)
            for x in xs: path.append((x,y,z))
    else:
        # start (0,7) end (0,0): rows 7..0, row7 L->R, row6 R->L, ...
        ys=range(NY-1,-1,-1)
        for y in ys:
            # direction: at y=7 go L->R, alternate
            xs=range(NX) if (NY-1-y)%2==0 else range(NX-1,-1,-1)
            for x in xs: path.append((x,y,z))
with open('solution.txt','w') as f:
    for v in path: f.write("%d %d %d\n"%v)
print(len(path))
