import sys
N=47
PIECE=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
used=set(); out=[]
for ln in open(sys.argv[1]):
    t=ln.split()
    if len(t)!=14: continue
    v=[int(s) for s in t]
    cells=[(v[2*i],v[2*i+1]) for i in range(7)]
    if len(set(cells))!=7: continue
    if any(not(0<=x<N and 0<=y<N) for x,y in cells): continue
    if norm(cells) not in shapes: continue
    if any(c in used for c in cells): continue
    for c in cells: used.add(c)
    out.append(cells)
with open(sys.argv[2],'w') as f:
    for cells in out:
        f.write(' '.join('%d %d'%(x,y) for x,y in cells)+'\n')
print("kept",len(out))
