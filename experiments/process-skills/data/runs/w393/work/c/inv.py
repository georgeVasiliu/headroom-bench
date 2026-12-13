import numpy as np, itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
s=set();cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
S=sorted(s)
N=47
def nullspace(A):
    # A: list of rows (ints). Return basis of rational null space via fractions -> use sympy-free gaussian elim with Fraction
    from fractions import Fraction
    M=[[Fraction(v) for v in row] for row in A]
    rows=len(M); cols=len(M[0]) if rows else 0
    piv=[]; r=0
    for c in range(cols):
        pr=None
        for i in range(r,rows):
            if M[i][c]!=0: pr=i;break
        if pr is None: continue
        M[r],M[pr]=M[pr],M[r]
        pv=M[r][c]
        M[r]=[v/pv for v in M[r]]
        for i in range(rows):
            if i!=r and M[i][c]!=0:
                f=M[i][c]
                M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        piv.append(c); r+=1
        if r==rows: break
    free=[c for c in range(cols) if c not in piv]
    basis=[]
    for f in free:
        v=[Fraction(0)]*cols; v[f]=Fraction(1)
        for i,c in enumerate(piv):
            v[c]=-M[i][f]
        basis.append(v)
    return basis
for p in range(2,9):
    for q in range(2,9):
        A=[]
        for sh in S:
            for a in range(p):
                for b in range(q):
                    row=[0]*(p*q)
                    for (x,y) in sh:
                        row[((a+x)%p)*q+((b+y)%q)]+=1
                    A.append(row)
        B=nullspace(A)
        if not B: continue
        # board sum vector: count of cells with (x mod p,y mod q)
        cnt=[0]*(p*q)
        for x in range(N):
            for y in range(N):
                cnt[(x%p)*q+(y%q)]+=1
        interesting=[]
        for v in B:
            bs=sum(v[i]*cnt[i] for i in range(p*q))
            if bs!=0: interesting.append((v,bs))
        if interesting:
            print('p,q',p,q,'nullspace dim',len(B),'nonzero board-sum invariants',len(interesting))
            v,bs=interesting[0]
            # print pattern
            print('  board sum =',bs)
            for x in range(p):
                print('   ',[str(v[x*q+y]) for y in range(q)])
