from fractions import Fraction
import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def solve(p,q):
    # variables w[i][j], i in p, j in q
    n=p*q
    def vid(i,j): return (i%p)*q+(j%q)
    # constraints: for each orientation, all translations have equal sum -> differences
    rows=[]
    for s in shapes:
        # all translations on torus
        sums=[]
        for tx in range(p):
            for ty in range(q):
                sums.append([vid(x+tx,y+ty) for x,y in s])
        base=sums[0]
        for other in sums[1:]:
            r=[0]*n
            for v in base: r[v]+=1
            for v in other: r[v]-=1
            rows.append(r)
    # Also require const != 0? We want to find w with all sums equal.
    # Gaussian elimination over rationals
    import copy
    A=[row[:] for row in rows]
    m=len(A)
    piv=[]
    r=0
    for c in range(n):
        pr=None
        for i in range(r,m):
            if A[i][c]!=0: pr=i;break
        if pr is None: continue
        A[r],A[pr]=A[pr],A[r]
        pv=A[r][c]
        A[r]=[Fraction(x,pv) for x in A[r]]
        for i in range(m):
            if i!=r and A[i][c]!=0:
                f=A[i][c]
                A[i]=[a-f*b for a,b in zip(A[i],A[r])]
        piv.append(c); r+=1
        if r==m: break
    free=[c for c in range(n) if c not in piv]
    return piv,free,p,q

for p in range(1,9):
    for q in range(1,9):
        piv,free,p_,q_=solve(p,q)
        if free:
            print(p,q,'dim',len(free),'free',free[:10])
