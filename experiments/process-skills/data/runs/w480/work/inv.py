from fractions import Fraction
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)

def nullspace(p,q):
    n=p*q
    rows=[]
    for s in shapes:
        for a in range(p):
            for b in range(q):
                r=[0]*n
                for (x,y) in s:
                    r[((x+a)%p)*q+((y+b)%q)]+=1
                rows.append(r)
    # gaussian elimination
    m=len(rows); piv=[]
    row=0
    for col in range(n):
        pr=None
        for i in range(row,m):
            if rows[i][col]!=0: pr=i;break
        if pr is None: continue
        rows[row],rows[pr]=rows[pr],rows[row]
        f=Fraction(rows[row][col])
        rows[row]=[Fraction(v)/f for v in rows[row]]
        for i in range(m):
            if i!=row and rows[i][col]!=0:
                g=rows[i][col]
                rows[i]=[a-g*b for a,b in zip(rows[i],rows[row])]
        piv.append(col); row+=1
        if row==m: break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[Fraction(0)]*n; v[fc]=1
        for i,c in enumerate(piv):
            v[c]=-rows[i][fc]
        basis.append(v)
    return basis,piv

for (p,q) in [(7,4),(7,7),(4,7),(7,14),(14,7),(5,7),(7,5),(3,7),(7,3),(14,14),(2,7),(7,2)]:
    b,piv=nullspace(p,q)
    print(p,q,"nullspace dim",len(b))
    for v in b[:4]:
        print("  ", [str(x) for x in v])
