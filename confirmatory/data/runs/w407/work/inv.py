from fractions import Fraction
from itertools import product
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    res=set()
    cur=P
    for f in (0,1):
        cur=P
        for r in range(4):
            cs=[(y,-x) for (x,y) in cur]
            cur=cs
            sh=tuple(sorted((x-mx,y-my) for (x,y) in cur for mx in [min(c[0] for c in cur)] for my in [min(c[1] for c in cur)]))
            sh=tuple(sorted([(x-min(c[0] for c in cur),y-min(c[1] for c in cur)) for (x,y) in cur]))
            res.add(sh)
            if f:
                pass
    # do properly: rotations of P and of mirror(P)
    res=set()
    for base in (P,[(-x,y) for (x,y) in P]):
        cur=base
        for r in range(4):
            cur=[(y,-x) for (x,y) in cur]
            mx=min(c[0] for c in cur); my=min(c[1] for c in cur)
            res.add(tuple(sorted((x-mx,y-my) for (x,y) in cur)))
    return sorted(res)
O=orients()
print(len(O))
for a in range(2,8):
  for b in range(2,8):
    # weights on Z_a x Z_b
    n=a*b
    rows=[]
    base=None
    for sh in O:
        for dx in range(a):
            for dy in range(b):
                ind=[0]*n
                for (x,y) in sh:
                    ind[((x+dx)%a)*b+((y+dy)%b)]+=1
                if base is None: base=ind; continue
                rows.append([ind[i]-base[i] for i in range(n)])
    # null space of rows (integer). use sympy? do rational gaussian elimination
    m=len(rows)
    M=[[Fraction(v) for v in r] for r in rows]
    piv=[]; r=0
    for c in range(n):
        p=None
        for i in range(r,m):
            if M[i][c]!=0: p=i;break
        if p is None: continue
        M[r],M[p]=M[p],M[r]
        pv=M[r][c]
        M[r]=[v/pv for v in M[r]]
        for i in range(m):
            if i!=r and M[i][c]!=0:
                f=M[i][c]
                M[i]=[M[i][j]-f*M[r][j] for j in range(n)]
        piv.append(c); r+=1
        if r==m: break
    free=[c for c in range(n) if c not in piv]
    if not free: continue
    # basis vectors
    basis=[]
    for fc in free:
        v=[Fraction(0)]*n
        v[fc]=Fraction(1)
        for i,c in enumerate(piv):
            v[c]=-M[i][fc]
        basis.append(v)
    # counts of residue classes on 47x47 board
    cnt=[0]*n
    for x in range(47):
        for y in range(47):
            cnt[(x%a)*b+(y%b)]+=1
    # for each basis vector (and small combos), compute piece sum C and board total
    import itertools
    found=[]
    for comb in itertools.product([-2,-1,0,1,2],repeat=len(basis)):
        if all(c==0 for c in comb): continue
        w=[sum(comb[i]*basis[i][j] for i in range(len(basis))) for j in range(n)]
        # piece sums
        ss=set()
        for sh in O:
            for dx in range(a):
                for dy in range(b):
                    s=sum(w[((x+dx)%a)*b+((y+dy)%b)] for (x,y) in sh)
                    ss.add(s)
        if len(ss)!=1: continue
        C=ss.pop()
        if C<=0: continue
        T=sum(w[j]*cnt[j] for j in range(n))
        ws=sorted(w)
        # best case: 4 holes with smallest weights, but must be distinct cells; approximate
        bound=(T-4*ws[0])/C
        if bound<315.5:
            found.append((float(bound),C,float(T),[str(x) for x in w]))
    for f in sorted(found)[:3]:
        print("a,b",a,b,"bound",f[0],"C",f[1],"T",f[2],f[3])
