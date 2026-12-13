P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
shapes=set()
cur=P
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    for s in (cur,[(-x,y) for x,y in cur]):
        mx=min(c[0] for c in s); my=min(c[1] for c in s)
        shapes.add(tuple(sorted((x-mx,y-my) for x,y in s)))
shapes=sorted(shapes)
p=2147483647
def nullspace(period, verbose=True):
    n=period*period
    rows=[]
    for sh in shapes:
        for tx in range(period):
            for ty in range(period):
                r=[0]*n
                for (x,y) in sh:
                    r[((y+ty)%period)*period+((x+tx)%period)]=1
                rows.append(r)
    # gaussian elimination mod p
    piv=[]
    r=0
    for c in range(n):
        pr=None
        for i in range(r,len(rows)):
            if rows[i][c]%p: pr=i;break
        if pr is None: continue
        rows[r],rows[pr]=rows[pr],rows[r]
        inv=pow(rows[r][c],p-2,p)
        rows[r]=[(v*inv)%p for v in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][c]%p:
                f=rows[i][c]
                rows[i]=[(a-f*b)%p for a,b in zip(rows[i],rows[r])]
        piv.append(c); r+=1
        if r==len(rows): break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[0]*n; v[fc]=1
        for i,c in enumerate(piv):
            v[c]=(-rows[i][fc])%p
        basis.append(v)
    if verbose: print("period",period,"rank",r,"nullity",len(basis))
    return basis
for per in [3,4,5,6,7,8,9,10,11,12,13,14]:
    nullspace(per)
