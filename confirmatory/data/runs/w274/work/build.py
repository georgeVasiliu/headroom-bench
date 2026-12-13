from strip import solve, region, OR
def block(W,H,ox,oy,holes=0,seed=1):
    r=solve(region(W,H,ox,oy),holes,timelimit=30.0,seed=seed)
    assert r, (W,H,ox,oy)
    out=[]
    cells=sorted(region(W,H,ox,oy))
    for p in r:
        out.append([cells[i] for i in p])
    return out
allp=[]
# 42x42 as 7x7 blocks
for bx in range(0,42,7):
    for by in range(0,42,7):
        allp+=block(7,7,bx,by)
# right strip 5 wide, 42 tall as 5x7 blocks (x=42..46, y=0..41)
for by in range(0,42,7):
    allp+=block(5,7,42,by)
# bottom strip 42x5 (x=0..41, y=42..46) as 7x5 blocks
for bx in range(0,42,7):
    allp+=block(7,5,bx,42)
# corner 5x5 at (42,42) with 4 holes
allp+=block(5,5,42,42,holes=4)
print(len(allp))
with open('solution.txt','w') as f:
    for p in allp:
        f.write(' '.join('%d %d'%(c[0],c[1]) for c in p)+'\n')
