from fractions import Fraction as F
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)

def analyze(p):
    n=p*p
    # unknowns w[0..n-1], plus C ; equations: for each shape, each translation (a,b) in p x p:
    # sum w[(x+a)%p,(y+b)%p] = C   ->  rows
    rows=[]
    for s in shapes:
        for a in range(p):
            for b in range(p):
                row=[F(0)]*(n+1)
                for (x,y) in s:
                    row[((x+a)%p)*p+((y+b)%p)]+=1
                row[n]=F(-1)
                rows.append(row)
    # gaussian elimination
    m=len(rows); cols=n+1
    piv=[]; r=0
    for c in range(cols):
        pr=None
        for i in range(r,m):
            if rows[i][c]!=0: pr=i;break
        if pr is None: continue
        rows[r],rows[pr]=rows[pr],rows[r]
        pv=rows[r][c]
        rows[r]=[x/pv for x in rows[r]]
        for i in range(m):
            if i!=r and rows[i][c]!=0:
                f=rows[i][c]
                rows[i]=[rows[i][j]-f*rows[r][j] for j in range(cols)]
        piv.append(c); r+=1
        if r==m: break
    free=[c for c in range(cols) if c not in piv]
    print("p=",p,"rank",r,"free cols",free)
    # basis of null space
    basis=[]
    for fc in free:
        v=[F(0)]*cols
        v[fc]=F(1)
        for i,pc in enumerate(piv):
            v[pc]=-rows[i][fc]
        basis.append(v)
    for v in basis:
        w=v[:n]
        C=v[n]
        print("  C=",C,"w=",[str(x) for x in w])
    return basis
for p in [2,3,4,5,7]:
    analyze(p)
