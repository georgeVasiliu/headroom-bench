import sys
pat=[[(0,0),(0,2),(1,0),(1,1),(1,2),(2,2),(3,2)],
[(2,-2),(2,0),(3,-2),(3,-1),(3,0),(4,0),(5,0)],
[(4,-1),(5,-1),(6,-1),(6,0),(6,1),(7,-1),(7,1)],
[(2,1),(3,1),(4,1),(4,2),(4,3),(5,1),(5,3)],
[(5,2),(5,4),(6,2),(6,3),(6,4),(7,4),(8,4)],
[(0,3),(1,3),(2,3),(2,4),(2,5),(3,3),(3,5)],
[(3,4),(3,6),(4,4),(4,5),(4,6),(5,6),(6,6)],
[(-2,5),(-1,5),(0,5),(0,6),(0,7),(1,5),(1,7)],
[(1,6),(1,8),(2,6),(2,7),(2,8),(3,8),(4,8)],
[(3,7),(4,7),(5,7),(5,8),(5,9),(6,7),(6,9)],
[(-1,8),(-1,10),(0,8),(0,9),(0,10),(1,10),(2,10)],
[(1,9),(2,9),(3,9),(3,10),(3,11),(4,9),(4,11)],
[(4,10),(4,12),(5,10),(5,11),(5,12),(6,12),(7,12)],
[(-1,11),(0,11),(1,11),(1,12),(1,13),(2,11),(2,13)]]
out=[]
# pattern region 42x42
used=set()
for pc in pat:
    for i in range(-2,9):
        for j in range(-2,5):
            dx=i*7; dy=j*14
            cells=[(x+dx,y+dy) for x,y in pc]
            if all(0<=x<42 and 0<=y<42 for x,y in cells):
                assert not any(c in used for c in cells)
                used.update(cells); out.append(cells)
print("pattern region pieces",len(out))
# right strip 5x47 at x=42..46 : DP w=5(y) L=47(x) -> board (42+ys, xs)
for line in open('/work/s5x47.txt'):
    v=list(map(int,line.split()))
    if not v: continue
    cells=[(42+v[2*i+1], v[2*i]) for i in range(7)]
    assert all(0<=x<47 and 0<=y<47 for x,y in cells),cells
    assert not any(c in used for c in cells)
    used.update(cells); out.append(cells)
n1=len(out)
# bottom strip 42x5 at y=42..46, x=0..41 : DP w=5(y) L=42(x) -> board (xs, 42+ys)
for line in open('/work/s5x42.txt'):
    v=list(map(int,line.split()))
    if not v: continue
    cells=[(v[2*i], 42+v[2*i+1]) for i in range(7)]
    assert all(0<=x<47 and 0<=y<47 for x,y in cells)
    assert not any(c in used for c in cells)
    used.update(cells); out.append(cells)
print("total",len(out))
with open('/work/sol307.txt','w') as f:
    for cells in out:
        f.write(' '.join('%d %d'%(x,y) for x,y in cells)+'\n')
