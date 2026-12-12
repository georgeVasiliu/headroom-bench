import sys
base=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set(); cur=base
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def tiletorus(W,H):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    n=len(cells)
    if n%7: return None
    pls=set()
    for s in shapes:
        for dx in range(W):
            for dy in range(H):
                pls.add(tuple(sorted(idx[((p[0]+dx)%W,(p[1]+dy)%H)] for p in s)))
    pls=sorted(pls)
    bycell=[[] for _ in cells]
    for p in pls:
        for c in p: bycell[c].append(p)
    used=[0]*n; sol=[]
    def rec(rem):
        if rem==0: return True
        i=-1
        for j in range(n):
            if used[j]==0: i=j;break
        if i<0: return False
        for p in bycell[i]:
            if all(used[c]==0 for c in p):
                for c in p: used[c]=1
                sol.append(p)
                if rec(rem-1): return True
                sol.pop()
                for c in p: used[c]=0
        return False
    ok=rec(n//7)
    return sol if ok else None
for W in range(1,22):
    for H in range(1,22):
        if W*H%7 or W*H>200: continue
        r=tiletorus(W,H)
        if r: print("TILE",W,H,len(r))
print("done")
