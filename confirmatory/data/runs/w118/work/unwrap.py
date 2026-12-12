import itertools, sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
print("shapes",len(shapes))
lines=[l.split() for l in open('/work/t714.txt') if l.strip()]
pcs=[frozenset((int(l[2*i]),int(l[2*i+1])) for i in range(7)) for l in lines]
print("pieces",len(pcs))
X,Y=14,7
planes=[]
for pc in pcs:
    got=None
    for s in shapes:
        for dx in range(X):
            for dy in range(Y):
                t=frozenset(((x+dx)%X,(y+dy)%Y) for (x,y) in s)
                if t==pc:
                    got=[(x+dx,y+dy) for (x,y) in s]
                    break
            if got: break
        if got: break
    assert got, pc
    planes.append(got)
# check: all pieces distinct modulo period, and cover the torus
cov=set()
for p in planes:
    for (x,y) in p:
        k=(x%X,y%Y)
        assert k not in cov, k
        cov.add(k)
assert len(cov)==X*Y
print("unwrapped ok; x-range", min(min(c[0] for c in p) for p in planes), max(max(c[0] for c in p) for p in planes),
      "y-range", min(min(c[1] for c in p) for p in planes), max(max(c[1] for c in p) for p in planes))
N=47
best=None
for a in range(X):
    for b in range(Y):
        tot=0; used=set(); sel=[]
        for pa in range(-2,5):
            for pb in range(-2,9):
                for p in planes:
                    q=[(x+X*pa+a,y+Y*pb+b) for (x,y) in p]
                    if all(0<=c[0]<N and 0<=c[1]<N for c in q):
                        if any(c in used for c in q): continue
                        for c in q: used.add(c)
                        sel.append(q); tot+=1
        if best is None or tot>best[0]:
            best=(tot,a,b,sel)
print("best shift pieces",best[0],"a,b",best[1],best[2])
sel=best[3]
with open('/work/pre2.txt','w') as f:
    for p in sel:
        f.write(' '.join('%d %d'%(x,y) for (x,y) in p)+'\n')
print("written", len(sel))
