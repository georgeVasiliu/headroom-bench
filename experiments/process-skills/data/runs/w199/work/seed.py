P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
W,H=7,14
# torus exact cover via DFS
pls={}
for s in shapes:
    for ox in range(W):
        for oy in range(H):
            m=frozenset(((ox+a)%W,(oy+b)%H) for a,b in s)
            if len(m)==7: pls[(s,ox,oy)]=m
keys=list(pls)
bycell=[[] for _ in range(W*H)]
for i,k in enumerate(keys):
    for (a,b) in pls[k]: bycell[b*W+a].append(i)
occ=[False]*(W*H); sol=[]
def rec():
    if len(sol)==W*H//7: return True
    best=None;bl=99
    for c in range(W*H):
        if occ[c]:continue
        l=0
        for i in bycell[c]:
            ok=True
            for (a,b) in pls[keys[i]]:
                if occ[b*W+a]: ok=False;break
            if ok:l+=1
        if l<bl: bl=l;best=c
        if l==0:break
    if bl==0: return False
    for i in bycell[best]:
        ok=True
        for (a,b) in pls[keys[i]]:
            if occ[b*W+a]: ok=False;break
        if not ok: continue
        for (a,b) in pls[keys[i]]: occ[b*W+a]=True
        sol.append(keys[i])
        if rec(): return True
        sol.pop()
        for (a,b) in pls[keys[i]]: occ[b*W+a]=False
    return False
assert rec()
print("torus pieces",len(sol))
for s,ox,oy in sol: print(s,ox,oy)
# build best-phase packing of 47x47
N=47
best=None
for px in range(W):
    for py in range(H):
        occ2=set(); pieces=[]
        ok=True
        for (s,ox,oy) in sol:
            for i in range(-1,9):
                for j in range(-1,5):
                    bx=ox+i*W+px; by=oy+j*H+py
                    cells=[(bx+a,by+b) for a,b in s]
                    if all(0<=x<N and 0<=y<N for x,y in cells):
                        if any(c in occ2 for c in cells): ok=False
                        else:
                            for c in cells: occ2.add(c)
                            pieces.append(cells)
        if best is None or len(pieces)>len(best[0]): best=(pieces,px,py)
pieces,px,py=best
print("best phase",px,py,"pieces",len(pieces),"uncovered",N*N-7*len(pieces))
with open('/work/seed.txt','w') as f:
    for cells in pieces:
        f.write(' '.join('%d %d'%c for c in cells)+'\n')
