from fractions import Fraction as F
import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def rots(c):
    out=set(); cur=list(c)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        out.add(norm(cur)); out.add(norm([(-x,y) for x,y in cur]))
    return sorted(out)
S=rots(P)
# period p weights: unknown w[a][b] a,b in 0..p-1
def nullspace(rows, n):
    # rows list of lists of Fractions, return basis of nullspace
    M=[r[:] for r in rows]
    piv=[]; r=0
    for c in range(n):
        pr=None
        for i in range(r,len(M)):
            if M[i][c]!=0: pr=i;break
        if pr is None: continue
        M[r],M[pr]=M[pr],M[r]
        f=M[r][c]
        M[r]=[v/f for v in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]!=0:
                g=M[i][c]
                M[i]=[a-g*b for a,b in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==len(M): break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[F(0)]*n; v[fc]=F(1)
        for i,pc in enumerate(piv):
            v[pc]=-M[i][fc]
        basis.append(v)
    return basis
for p in [2,3,4,5,6,7]:
    n=p*p
    rows=[]
    for s in S:
        for dx in range(p):
            for dy in range(p):
                row=[F(0)]*n
                for x,y in s:
                    row[((x+dx)%p)*p+((y+dy)%p)]+=1
                rows.append(row)
    B=nullspace(rows,n)
    print("period",p,"nullspace dim",len(B))
    for v in B:
        print("   ",[str(v[i]) for i in range(n)])
