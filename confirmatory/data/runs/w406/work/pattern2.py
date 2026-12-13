import sys
sys.setrecursionlimit(100000)
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
a,b=7,14
N=a*b; full=(1<<N)-1
pls={}
for s in shapes:
    for dx in range(a):
        for dy in range(b):
            m=0
            for x,y in s:
                m|=1<<(((y+dy)%b)*a+((x+dx)%a))
            pls.setdefault(m,(s,dx,dy))
pl=sorted(pls)
bycell=[[] for _ in range(N)]
for m in pl:
    mm=m
    while mm:
        lb=mm&-mm; i=lb.bit_length()-1; mm^=lb
        bycell[i].append(m)
sol=[]
def rec(occ):
    if occ==full: return True
    inv=(~occ)&full
    mm=inv; bc=-1; bv=99
    while mm:
        lb=mm&-mm; i=lb.bit_length()-1; mm^=lb
        c=sum(1 for m in bycell[i] if m&occ==0)
        if c<bv: bv=c;bc=i
        if c==0: return False
    for m in bycell[bc]:
        if m&occ==0:
            if rec(occ|m):
                sol.append(m); return True
    return False
assert rec(0)
reps=[pls[m] for m in sol]
B=47
pieces=[]
for (s,dx,dy) in reps:
    for i in range(-4,8):
        for j in range(-4,8):
            ax,ay=dx+a*i, dy+b*j
            cells=[(x+ax,y+ay) for x,y in s]
            if all(0<=x<B and 0<=y<B for x,y in cells):
                pieces.append(cells)
# dedupe
seen=set(); uniq=[]
for p in pieces:
    k=tuple(sorted(p))
    if k in seen: continue
    seen.add(k); uniq.append(p)
cov=set(); bad=0
for p in uniq:
    for c in p:
        if c in cov: bad+=1
        cov.add(c)
print("pieces",len(uniq),"covered",len(cov),"overlaps",bad,"holes",B*B-len(cov))
# also try offsets of the whole pattern to maximize pieces fully inside
best=None
for ox in range(7):
    for oy in range(14):
        cnt=0; c2=set(); ok=True
        for (s,dx,dy) in reps:
            for i in range(-4,8):
                for j in range(-4,8):
                    ax,ay=dx+a*i+ox, dy+b*j+oy
                    cells=[(x+ax,y+ay) for x,y in s]
                    if all(0<=x<B and 0<=y<B for x,y in cells):
                        cnt+=1
        # count unique
        if best is None or cnt>best[0]: best=(cnt,ox,oy)
print("best offset raw count",best)
with open('bulk.txt','w') as f:
    for p in uniq:
        f.write(' '.join('%d %d'%(x,y) for x,y in p)+'\n')
