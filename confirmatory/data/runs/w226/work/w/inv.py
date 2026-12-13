import itertools, numpy as np
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print("nshapes",len(shapes))
def nullspace_mod(M,m):
    M=M.copy()%m; rows,cols=M.shape; piv=[]; r=0
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if M[i,c]%m: p=i;break
        if p is None: continue
        M[[r,p]]=M[[p,r]]
        inv=pow(int(M[r,c]),-1,m)
        M[r]=(M[r]*inv)%m
        for i in range(rows):
            if i!=r and M[i,c]%m:
                M[i]=(M[i]-M[i,c]*M[r])%m
        piv.append(c); r+=1
        if r==rows: break
    free=[c for c in range(cols) if c not in piv]
    basis=[]
    for fc in free:
        v=np.zeros(cols,dtype=np.int64); v[fc]=1
        for i,pc in enumerate(piv):
            v[pc]=(-M[i,fc])%m
        basis.append(v)
    return basis
def search(p,q,m):
    # unknowns w[p*q], c  -> eq: sum - c = 0 for every placement
    N=p*q
    rows=[]
    for s in shapes:
        for dx in range(p):
            for dy in range(q):
                row=[0]*(N+1)
                for (x,y) in s: row[((dx+x)%p)*q+((dy+y)%q)]+=1
                row[N]-=1
                rows.append(row)
    M=np.array(rows,dtype=np.int64)
    basis=nullspace_mod(M,m)
    return basis,N
res=[]
for p in range(1,8):
    for q in range(1,8):
        for m in (2,3,5,7):
            b,N=search(p,q,m)
            for v in b:
                w=v[:N].reshape(p,q); c=int(v[N])%m
                if w.any():
                    res.append((p,q,m,c,w))
print("num invariants",len(res))
seen=set()
for (p,q,m,c,w) in res:
    key=(p,q,m,c,tuple(w.flatten()))
    if c!=0 and (p,q,m) not in seen:
        seen.add((p,q,m)); print("p,q,m,c=",p,q,m,c); print(w)
