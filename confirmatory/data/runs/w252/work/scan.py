import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
cur=list(P); shapes=set()
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
SH=sorted(shapes)
W=H=47
tor=[list(map(int,l.split())) for l in open('sol_14x7_0.txt') if l.strip()]
tor=[frozenset(((l[2*i])%14,(l[2*i+1])%7) for i in range(7)) for l in tor]
lifts=[]
for S in tor:
    found=None
    for s in SH:
        for dx in range(-4,15):
            for dy in range(-4,8):
                cs=tuple(sorted((x+dx,y+dy) for x,y in s))
                if found is None and frozenset(((x)%14,(y)%7) for x,y in cs)==S: found=cs
    lifts.append(found)
def region(b,ox,oy):
    fixed=[]
    for p in lifts:
        for i in range(-3,5):
            for j in range(-2,9):
                cs=[(x+14*i+ox,y+7*j+oy) for x,y in p]
                if all(0<=x<W-b and 0<=y<H-b for x,y in cs): fixed.append(cs)
    seen=set()
    for cs in fixed:
        for c in cs: seen.add(c)
    free=set((x,y) for y in range(H) for x in range(W) if (x,y) not in seen)
    return fixed,free
def isolated(free):
    cnt={c:0 for c in free}
    pls=[]
    for s in SH:
        for dx in range(-3,W):
            for dy in range(-3,H):
                cs=[(x+dx,y+dy) for x,y in s]
                if all(c in free for c in cs):
                    pls.append(cs)
                    for c in cs: cnt[c]+=1
    z=[c for c in free if cnt[c]==0]
    return len(z),len(pls)
for b in range(3,13):
    f,free=region(b,0,0)
    z,np=isolated(free)
    print("b",b,"fixed",len(f),"free",len(free),"free%7",len(free)%7,"isolated",z,"pls",np, flush=True)
