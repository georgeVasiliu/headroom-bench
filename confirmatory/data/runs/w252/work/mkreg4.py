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
                if frozenset(((x)%14,(y)%7) for x,y in cs)==S and found is None: found=cs
    lifts.append(found)
b=int(sys.argv[1]); ox=int(sys.argv[2]); oy=int(sys.argv[3])
fixed=[]
for p in lifts:
    for i in range(-3,5):
        for j in range(-2,9):
            cs=[(x+14*i+ox,y+7*j+oy) for x,y in p]
            if all(0<=x<W-b and 0<=y<H-b for x,y in cs): fixed.append(cs)
seen=set()
for cs in fixed:
    for c in cs: seen.add(c)
left=[(x,y) for y in range(H) for x in range(W) if (x,y) not in seen]
fn='mask_b%d_%d_%d.txt'%(b,ox,oy)
with open(fn,'w') as f:
    f.write("%d %d %d\n"%(W,H,len(left)))
    for x,y in left: f.write("%d %d\n"%(x,y))
with open('fixed_b%d_%d_%d.txt'%(b,ox,oy),'w') as f:
    for cs in fixed: f.write(' '.join('%d %d'%c for c in cs)+'\n')
print(fn,"fixed",len(fixed),"left",len(left),"mod7",len(left)%7)
