import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
MOD=10**9+7
def solve_nullspace(p,q):
    # variables w[i][j], i<p,j<q
    n=p*q
    rows=[]
    for s in shapes:
        for tx in range(p):
            for ty in range(q):
                r=[0]*n
                for x,y in s:
                    r[((x+tx)%p)*q+((y+ty)%q)] += 1
                rows.append([v%MOD for v in r])
    # gaussian elimination over MOD
    rows=[r for r in rows if any(r)]
    piv=[]
    rr=0
    for c in range(n):
        pivrow=None
        for i in range(rr,len(rows)):
            if rows[i][c]%MOD:
                pivrow=i;break
        if pivrow is None: continue
        rows[rr],rows[pivrow]=rows[pivrow],rows[rr]
        inv=pow(rows[rr][c],MOD-2,MOD)
        rows[rr]=[(v*inv)%MOD for v in rows[rr]]
        for i in range(len(rows)):
            if i!=rr and rows[i][c]%MOD:
                f=rows[i][c]
                rows[i]=[(a-f*b)%MOD for a,b in zip(rows[i],rows[rr])]
        piv.append(c); rr+=1
        if rr==len(rows): break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for f in free:
        v=[0]*n; v[f]=1
        for i,c in enumerate(piv):
            v[c]=(-rows[i][f])%MOD
        basis.append(v)
    return basis

for p,q in [(4,4),(3,4),(4,7),(7,4),(6,6),(8,8),(12,12)]:
    b=solve_nullspace(p,q)
    print(p,q,'dim',len(b))
    for v in b[:3]:
        print('  ', [v[i*q:(i+1)*q] for i in range(p)])
