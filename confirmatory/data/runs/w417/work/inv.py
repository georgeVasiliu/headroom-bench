from fractions import Fraction as F
import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def nullspace(rows,n):
    # rows: list of lists of Fractions, length n
    M=[r[:] for r in rows]
    piv=[]; r=0
    for c in range(n):
        p=None
        for i in range(r,len(M)):
            if M[i][c]!=0: p=i;break
        if p is None: continue
        M[r],M[p]=M[p],M[r]
        pv=M[r][c]
        M[r]=[v/pv for v in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]!=0:
                f=M[i][c]
                M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        piv.append(c); r+=1
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for f in free:
        v=[F(0)]*n; v[f]=F(1)
        for i,c in enumerate(piv):
            v[c]=-M[i][f]
        basis.append(v)
    return basis
for (a,b) in [(2,2),(2,4),(4,2),(4,4),(3,3),(7,1),(7,7),(4,1),(1,4),(2,7),(7,2),(3,7),(7,3)]:
    n=a*b
    rows=[]
    for s in S:
        for dy in range(-4,b+1):
            for dx in range(-4,a+1):
                cells=[(x+dx,y+dy) for x,y in s]
                if all(0<=x<a and 0<=y<b for x,y in cells):
                    v=[F(0)]*n
                    for x,y in cells: v[y*a+x]+=1
                    rows.append(v)
    bs=nullspace(rows,n)
    print(a,b,"nullspace dim",len(bs))
    for v in bs[:6]:
        print("   ", [str(x) for x in v])
