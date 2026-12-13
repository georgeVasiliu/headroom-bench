from fractions import Fraction as F
from itertools import product
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def solve(p,q):
    # vars: w[0..pq-1], C = index pq
    n=p*q+1
    rows=[]
    for o in S:
        for tx in range(p):
            for ty in range(q):
                r=[F(0)]*n
                for (x,y) in o:
                    r[((x+tx)%p)*q+((y+ty)%q)]+=1
                r[p*q]-=1
                rows.append(r)
    # gaussian elim
    piv=[]; rr=0
    for c in range(n):
        pr=None
        for i in range(rr,len(rows)):
            if rows[i][c]!=0: pr=i;break
        if pr is None: continue
        rows[rr],rows[pr]=rows[pr],rows[rr]
        pv=rows[rr][c]
        rows[rr]=[x/pv for x in rows[rr]]
        for i in range(len(rows)):
            if i!=rr and rows[i][c]!=0:
                f=rows[i][c]
                rows[i]=[a-f*b for a,b in zip(rows[i],rows[rr])]
        piv.append(c); rr+=1
        if rr==len(rows): break
    free=[c for c in range(n) if c not in piv]
    basis=[]
    for fc in free:
        v=[F(0)]*n; v[fc]=F(1)
        for i,c in enumerate(piv):
            v[c]=-rows[i][fc]
        basis.append(v)
    return basis
for p in range(1,9):
  for q in range(1,9):
    b=solve(p,q)
    if not b: continue
    # analyze board 47x47
    res=[]
    for v in b:
        B=sum(v[(x%p)*q+(y%q)] for x in range(47) for y in range(47))
        C=v[p*q]
        res.append((B,C))
    print(p,q,"dim",len(b),res)
