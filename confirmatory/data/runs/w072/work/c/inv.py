from fractions import Fraction
import itertools, sys

base=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(base)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
print("orientations",len(shapes))

def nullspace(p):
    n=p*p
    rows=[]
    for s in shapes:
        for tx in range(p):
            for ty in range(p):
                row=[0]*n
                for (x,y) in s:
                    row[((y+ty)%p)*p+((x+tx)%p)]+=1
                rows.append(row)
    # gaussian elimination
    basis=[]
    piv=[]
    M=[r[:] for r in rows]
    rank=0
    for col in range(n):
        pivrow=None
        for i in range(rank,len(M)):
            if M[i][col]!=0: pivrow=i;break
        if pivrow is None: continue
        M[rank],M[pivrow]=M[pivrow],M[rank]
        pv=M[rank][col]
        M[rank]=[Fraction(v,pv) for v in M[rank]]
        for i in range(len(M)):
            if i!=rank and M[i][col]!=0:
                f=M[i][col]
                M[i]=[a-f*b for a,b in zip(M[i],M[rank])]
        rank+=1
    free=[c for c in range(n) if not any(M[i][c]!=0 for i in range(rank))]
    # actually pivot columns
    pivcols=[]
    for i in range(rank):
        for c in range(n):
            if M[i][c]!=0: pivcols.append(c);break
    free=[c for c in range(n) if c not in pivcols]
    nulls=[]
    for f in free:
        v=[Fraction(0)]*n
        v[f]=Fraction(1)
        for i,c in enumerate(pivcols):
            v[c]=-M[i][f]
        nulls.append(v)
    return rank,free,nulls

for p in [2,3,4,5,6,7,8]:
    rank,free,nulls=nullspace(p)
    print("p=%d rank=%d nullity=%d"%(p,rank,len(nulls)))
    for v in nulls:
        # print pattern
        mx=max(abs(x) for x in v)
        if mx==0: continue
        vv=[x/mx for x in v]
        print("  pattern:", [str(vv[r*p:(r+1)*p]) for r in range(p)])
        # evaluate on 47x47 board
        T=Fraction(0)
        for y in range(47):
            for x in range(47):
                T+=v[(y%p)*p+(x%p)]
        print("   board total:",T, " maxabs cell:",float(mx))
