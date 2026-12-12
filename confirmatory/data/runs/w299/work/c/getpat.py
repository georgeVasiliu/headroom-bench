import time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
W,H=14,7
pls=set()
for s in shapes:
    for ox in range(W):
        for oy in range(H):
            cells=set(((ox+x)%W,(oy+y)%H) for x,y in s)
            if len(cells)!=7: continue
            m=0
            for (x,y) in cells: m|=1<<(y*W+x)
            pls.add(m)
pls=sorted(pls)
bycell={}
for m in pls:
    i=(m&-m).bit_length()-1
    bycell.setdefault(i,[]).append(m)
full=(1<<(W*H))-1
sol=[]
def rec(cov):
    if cov==full: return True
    inv=(~cov)&full
    i=(inv&-inv).bit_length()-1
    for m in bycell.get(i,()):
        if m&cov: continue
        sol.append(m)
        if rec(cov|m): return True
        sol.pop()
    return False
t0=time.time(); print(rec(0), len(sol), time.time()-t0)
# print pieces as cell lists
out=[]
for m in sol:
    cells=[(i%W,i//W) for i in range(W*H) if m>>i&1]
    out.append(cells)
with open('pat.txt','w') as f:
    for cells in out:
        f.write(" ".join("%d %d"%c for c in cells)+"\n")
print(len(out))
for r in range(H):
    print("".join("%X"%next(k for k,cells in enumerate(out) if (c,r) in cells) for c in range(W)))
