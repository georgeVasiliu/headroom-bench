from fractions import Fraction
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for (x,y) in cur]))
S=sorted(S)
def nullspace(k):
    n=k*k
    rows=[]
    # for each orientation, sums must be translation-invariant and equal to orientation 0 at t=0
    for o in S:
        for ty in range(k):
            for tx in range(k):
                r=[0]*(n+1)
                for (x,y) in o:
                    r[((x+tx)%k)*k+((y+ty)%k)]+=1
                for (x,y) in S[0]:
                    r[(x%k)*k+(y%k)]-=1
                r=r[:n]
                if any(r): rows.append(r)
    # gaussian elim
    rows=[[Fraction(v) for v in r] for r in rows]
    m=len(rows); piv=[]
    rr=0
    for c in range(n):
        p=None
        for i in range(rr,m):
            if rows[i][c]!=0: p=i;break
        if p is None: continue
        rows[rr],rows[p]=rows[p],rows[rr]
        pv=rows[rr][c]
        rows[rr]=[v/pv for v in rows[rr]]
        for i in range(m):
            if i!=rr and rows[i][c]!=0:
                f=rows[i][c]
                rows[i]=[a-f*b for a,b in zip(rows[i],rows[rr])]
        piv.append(c); rr+=1
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[Fraction(0)]*n; v[fc]=Fraction(1)
        for i,c in enumerate(piv):
            v[c]=-rows[i][fc]
        basis.append(v)
    return basis
for k in [2,3,4,5,6,7]:
    b=nullspace(k)
    print('k=',k,'nullity',len(b))
    for v in b[:4]:
        print('   ',[str(x) for x in v])
