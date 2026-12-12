exec(open('torus.py').read().split('for W in')[0])
r=solve(7,14,timeout=20)
print(len(r))
# convert bitmask to cell sets on 7x14 torus; output normalized positions of each piece
for m in r:
    cells=[]
    for i in range(98):
        if m>>i&1: cells.append((i%7,i//7))
    # shift to canonical
    mx=min(x for x,y in cells);my=min(y for x,y in cells)
    cells=sorted(((x-mx)%7,(y-my)%14) for x,y in cells)
    print(cells)
