from fractions import Fraction as F
from itertools import combinations
# variables: x[t][e] t in 0..3 = (x%2,y%2) colors, e in {0:offset(1,0),1:offset(0,1)}
# color index c = 2*a+b? use dict
cols=[(0,0),(0,1),(1,0),(1,1)]
def add(a,b): return ((a[0]+b[0])%2,(a[1]+b[1])%2)
E0=(1,0); E1=(0,1); D=(1,1)
board={(0,0):576,(0,1):552,(1,0):552,(1,1):529}
vars=[(t,e) for t in cols for e in (0,1)]
def row(c):
    r=[0]*len(vars)
    for i,(t,e) in enumerate(vars):
        coef=0
        if t==c: coef+=1
        if add(t,D)==c: coef+=3
        if add(t,(E0 if e==0 else E1))==c: coef+=3
        r[i]=coef
    return r
rows=[row(c) for c in cols]
rhs=[board[c] for c in cols]
best=F(0); bestx=None
for k in range(1,5):
    for sub in combinations(range(len(vars)),k):
        # solve rows (4 eqs) x_sub = rhs
        import itertools
        # gaussian elimination with fractions
        n=len(sub)
        A=[[F(rows[i][sub[j]]) for j in range(n)]+[F(rhs[i])] for i in range(4)]
        # solve least squares? overdetermined: n<=4, 4 equations
        # do elimination
        M=[r[:] for r in A]
        piv=[]; r0=0; ok=True
        for c in range(n):
            p=None
            for rr in range(r0,4):
                if M[rr][c]!=0: p=rr;break
            if p is None: ok=False;break
            M[r0],M[p]=M[p],M[r0]
            pv=M[r0][c]
            M[r0]=[v/pv for v in M[r0]]
            for rr in range(4):
                if rr!=r0 and M[rr][c]!=0:
                    f=M[rr][c]
                    M[rr]=[M[rr][j]-f*M[r0][j] for j in range(n+1)]
            piv.append(c); r0+=1
        if not ok: continue
        # check consistency of remaining rows
        bad=False
        for rr in range(r0,4):
            if any(M[rr][j]!=0 for j in range(n)) or M[rr][n]!=0: bad=True;break
        if bad: continue
        x=[F(0)]*len(vars)
        for i,c in enumerate(piv):
            x[sub[c]]=M[i][n]
        if any(v<0 for v in x): continue
        tot=sum(x)
        if tot>best: best=tot;bestx=x
print("LP bound (2x2 colouring):",float(best),best)
for v,val in zip(vars,bestx):
    if val: print(v,float(val))
