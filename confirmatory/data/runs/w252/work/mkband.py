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
                if found is None and frozenset(((x)%14,(y)%7) for x,y in cs)==S: found=cs
    lifts.append(found)
x0,y0,w,h=[int(v) for v in sys.argv[1:5]]
fixed=[]
for p in lifts:
    for i in range(-1,w//14+1):
        for j in range(-1,h//7+1):
            cs=[(x+14*i+x0,y+7*j+y0) for x,y in p]
            if all(x0<=x<x0+w and y0<=y<y0+h for x,y in cs): fixed.append(cs)
seen=set()
for cs in fixed:
    for c in cs: seen.add(c)
assert len(fixed)*7==len(seen), (len(fixed),len(seen))
assert len(fixed)*7==w*h
free=[(x,y) for y in range(H) for x in range(W) if (x,y) not in seen]
fn='band_%d_%d_%d_%d.txt'%(x0,y0,w,h)
with open(fn,'w') as f:
    f.write("%d %d %d\n"%(W,H,len(free)))
    for x,y in free: f.write("%d %d\n"%(x,y))
with open('bfixed_%d_%d_%d_%d.txt'%(x0,y0,w,h),'w') as f:
    for cs in fixed: f.write(' '.join('%d %d'%c for c in cs)+'\n')
print(fn,"fixed",len(fixed),"free",len(free),"free%7",len(free)%7)
