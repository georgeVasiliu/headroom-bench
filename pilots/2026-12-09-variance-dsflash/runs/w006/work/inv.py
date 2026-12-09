from fractions import Fraction
from itertools import product
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
def orients():
    s=set(); cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return [list(o) for o in s]
ORI=orients()
N=47
def solve_lp(a,b):
    # unknowns w[0..ab-1], C  (ab+1 unknowns)
    # equations: for each orientation, each translation mod (a,b): sum w - C = 0
    rows=[]
    for o in ORI:
        for tx in range(a):
            for ty in range(b):
                r=[0]*(a*b+1)
                for (x,y) in o:
                    r[((tx+x)%a)*b+((ty+y)%b)]+=1
                r[a*b]-=1
                rows.append(r)
    # gaussian elimination to find nullspace basis
    ncol=a*b+1
    mat=[[Fraction(v) for v in r] for r in rows]
    piv=[]; r=0
    for c in range(ncol):
        pr=None
        for i in range(r,len(mat)):
            if mat[i][c]!=0: pr=i;break
        if pr is None: continue
        mat[r],mat[pr]=mat[pr],mat[r]
        pv=mat[r][c]
        mat[r]=[v/pv for v in mat[r]]
        for i in range(len(mat)):
            if i!=r and mat[i][c]!=0:
                f=mat[i][c]
                mat[i]=[mat[i][j]-f*mat[r][j] for j in range(ncol)]
        piv.append(c); r+=1
    free=[c for c in range(ncol) if c not in piv]
    basis=[]
    for fc in free:
        vec=[Fraction(0)]*ncol
        vec[fc]=Fraction(1)
        for i,c in enumerate(piv):
            vec[c]=-mat[i][fc]
        basis.append(vec)
    return basis
for a in range(1,7):
    for b in range(1,7):
        bas=solve_lp(a,b)
        if not bas: continue
        # check if exists solution with C=1
        for v in bas:
            if v[a*b]!=0:
                w=[v[i]/v[a*b] for i in range(a*b)]
                C=Fraction(1)
                if all(x>=0 for x in w):
                    tot=sum(w[(x%a)*b+(y%b)] for x in range(N) for y in range(N))
                    print("period",a,b,"total",tot, float(tot))
        print("period",a,b,"nullity",len(bas))
