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
print("fundamental pieces",len(sol))
reps=[]
for m in sol:
    s,dx,dy=pls[m]
    reps.append((s,dx,dy))
# check all distinct mod lattice
# generate plane pieces over [0,42)x[0,42)
X,Y=42,42
pieces=[]
for (s,dx,dy) in reps:
    for i in range(-3,7):
        for j in range(-3,7):
            ax,ay=dx+a*i, dy+b*j
            cells=[(x+ax,y+ay) for x,y in s]
            if all(0<=x<X and 0<=y<Y for x,y in cells):
                pieces.append(cells)
print("bulk pieces",len(pieces))
cov=set()
for p in pieces:
    for c in p:
        assert c not in cov, ("overlap",c)
        cov.add(c)
print("covered",len(cov),"expect",X*Y)
with open('bulk.txt','w') as f:
    for p in pieces:
        f.write(' '.join('%d %d'%(x,y) for x,y in p)+'\n')
