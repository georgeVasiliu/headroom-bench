import itertools, numpy as np
from fractions import Fraction
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(shapes)

def nullspace(M):
    # M: list of rows (list of Fractions) -> basis of nullspace
    M=[list(r) for r in M]
    n=len(M[0]) if M else 0
    piv=[]; r=0
    for c in range(n):
        p=None
        for i in range(r,len(M)):
            if M[i][c]!=0: p=i;break
        if p is None: continue
        M[r],M[p]=M[p],M[r]
        pv=M[r][c]
        M[r]=[x/pv for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]!=0:
                f=M[i][c]
                M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[Fraction(0)]*n; v[fc]=Fraction(1)
        for i,pc in enumerate(piv):
            v[pc]=-M[i][fc]
        basis.append(v)
    return basis

for (p,q) in [(3,4),(4,3),(7,7),(7,1),(1,7),(7,2),(2,7),(7,3),(3,7),(7,4),(4,7),(7,6),(6,7),(14,2),(2,14),(7,14),(14,7),(5,5),(3,3),(6,6)]:
    n=p*q
    rows=[]
    for s in SH:
        # translations
        sums=[]
        for t in itertools.product(range(p),range(q)):
            r=[Fraction(0)]*n
            for (x,y) in s:
                r[((x+t[0])%p)*q+((y+t[1])%q)]+=1
            sums.append(r)
        for k in range(1,len(sums)):
            rows.append([a-b for a,b in zip(sums[k],sums[0])])
    B=nullspace(rows)
    print(p,q,'dim',len(B))
    for v in B:
        print('   ', [ (i//q,i%q,int(v[i])) for i in range(n) if v[i]!=0])
