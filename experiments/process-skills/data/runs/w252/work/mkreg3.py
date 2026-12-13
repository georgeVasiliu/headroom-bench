import sys
W=H=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
cur=list(P); shapes=set()
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
SH=sorted(shapes)
tor=[list(map(int,l.split())) for l in open('sol_14x7_0.txt') if l.strip()]
tor=[frozenset(((l[2*i])%14,(l[2*i+1])%7) for i in range(7)) for l in tor]
lifts=[]
for S in tor:
    found=None
    for s in SH:
        for dx in range(-4,15):
            for dy in range(-4,8):
                cs=tuple(sorted((x+dx,y+dy) for x,y in s))
                if frozenset(((x)%14,(y)%7) for x,y in cs)==S:
                    if found is None: found=cs
    lifts.append(found)
print("lifts found",sum(1 for l in lifts if l))
def build(ox,oy):
    pieces=[]
    for p in lifts:
        if p is None: continue
        for i in range(-3,5):
            for j in range(-2,9):
                cs=[(x+14*i+ox,y+7*j+oy) for x,y in p]
                if all(0<=x<W and 0<=y<H for x,y in cs): pieces.append(cs)
    seen=set(); bad=0
    for cs in pieces:
        for c in cs:
            if c in seen: bad+=1
            seen.add(c)
    return pieces,seen,bad
best=None
for ox in range(14):
    for oy in range(7):
        p,s,bad=build(ox,oy)
        if bad: print("overlap",ox,oy,bad); continue
        left=W*H-len(s)
        if best is None or left<best[0]: best=(left,ox,oy,len(p))
        print(ox,oy,"pieces",len(p),"left",left,"mod7",left%7)
print("best",best)
