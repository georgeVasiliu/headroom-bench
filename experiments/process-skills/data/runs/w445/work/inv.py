import itertools, numpy as np
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    res=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        for refl in (False,True):
            c=[(-x,y) for (x,y) in cur] if refl else cur[:]
            mx=min(a for a,b in c); my=min(b for a,b in c)
            res.add(tuple(sorted((a-mx,b-my) for a,b in c)))
    return sorted(res)
OR=orients()

def nullspace_mod(M, p):
    # M: list of rows (ints) mod p, returns basis of nullspace over GF(p)
    M=[[x%p for x in row] for row in M]
    rows=len(M); cols=len(M[0]) if rows else 0
    piv=[]; r=0
    for c in range(cols):
        pr=None
        for i in range(r,rows):
            if M[i][c]%p: pr=i; break
        if pr is None: continue
        M[r],M[pr]=M[pr],M[r]
        inv=pow(M[r][c],p-2,p)
        M[r]=[(x*inv)%p for x in M[r]]
        for i in range(rows):
            if i!=r and M[i][c]%p:
                f=M[i][c]
                M[i]=[(a-f*b)%p for a,b in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==rows: break
    free=[c for c in range(cols) if c not in piv]
    basis=[]
    for f in free:
        v=[0]*cols; v[f]=1
        for i,c in enumerate(piv):
            v[c]=(-M[i][f])%p
        basis.append(v)
    return basis

def analyze(pp,qq,verbose=True):
    cells=[(x,y) for y in range(qq) for x in range(pp)]
    idx={c:i for i,c in enumerate(cells)}
    n=len(cells)
    rows=[]
    for o in OR:
        for t in cells:
            row=[0]*(n+1)
            for (a,b) in o:
                row[idx[((a+t[0])%pp,(b+t[1])%qq)]]+=1
            row[n]=-1   # K
            rows.append(row)
    basis=nullspace_mod(rows,1000003)
    res=[]
    for v in basis:
        w=v[:n]; K=v[n]%1000003
        S=sum(w)%1000003
        # condition for rectangle tiling: 7*S == pp*qq*K
        ok = (7*S - pp*qq*K)%1000003==0
        res.append((S,K,ok))
    if verbose:
        print("period",pp,qq,"nullspace dim",len(basis))
        for S,K,ok in res:
            print("   S",S,"K",K,"rectOK",ok)
    return basis
for pp,qq in [(1,1),(2,2),(2,1),(4,4),(2,4),(4,2),(7,7),(7,1),(1,7),(3,3),(6,6),(7,2),(2,7),(7,4),(4,7),(3,7),(7,3),(7,14),(14,7)]:
    analyze(pp,qq)
