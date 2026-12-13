import sys, itertools, json
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
W,H=14,7
pls=set()
for s in shapes:
    w=max(x for x,y in s); h=max(y for x,y in s)
    for dx in range(W):
        for dy in range(H):
            cells=frozenset(((x+dx)%W,(y+dy)%H) for x,y in s)
            if len(cells)==7: pls.add(cells)
pls=[tuple(sorted(p)) for p in pls]
idx=lambda c: c[0]*H+c[1]
pls=[tuple(idx(c) for c in p) for p in pls]
NC=W*H
byc=[[] for _ in range(NC)]
for i,p in enumerate(pls):
    for c in p: byc[c].append(i)
covered=[False]*NC; sol=[]
def rec(cnt):
    if cnt==0: return True
    best=-1;besto=None
    for c in range(NC):
        if covered[c]: continue
        o=[i for i in byc[c] if not any(covered[x] for x in pls[i])]
        if best<0 or len(o)<len(besto):
            best=c;besto=o
            if not o: break
    if not besto: return False
    for i in besto:
        for c in pls[i]: covered[c]=True
        sol.append(i)
        if rec(cnt-7): return True
        sol.pop()
        for c in pls[i]: covered[c]=False
    return False
assert rec(NC)
tiles=[]
for i in sol:
    cells=set((c//H, c%H) for c in pls[i])
    # find representative
    found=None
    for s in shapes:
        for tx in range(W):
            for ty in range(H):
                if set(((x+tx)%W,(y+ty)%H) for x,y in s)==cells:
                    found=[(x+tx,y+ty) for x,y in s]; break
            if found: break
        if found: break
    tiles.append(found)
print("num tiles",len(tiles))
for t in tiles: print(sorted(t))
# replicate and count for board N x N
def count(N):
    best=0;bestset=None
    for ox in range(14):
        for oy in range(7):
            used=set(); cnt=0; pl=[]
            for i in range(-2,6):
                for j in range(-2,12):
                    for t in tiles:
                        cells=[(x+ox+14*i, y+oy+7*j) for x,y in t]
                        if all(0<=x<N and 0<=y<N for x,y in cells) and not any(c in used for c in cells):
                            for c in cells: used.add(c)
                            cnt+=1; pl.append(cells)
            if cnt>best: best=cnt;bestset=pl
    return best,bestset
N=47
b,pl=count(N)
print("periodic fill 47x47:",b)
json.dump(pl,open('/work/periodic.json','w'))
