P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for (x,y) in cur]))
S=sorted(S)
import itertools
def lp_bound(classes, capfun, K):
    # types: for each shape, for each translation parity vector mod (mx,my) covering all parities
    # use mod K in x and y => K*K classes; translation parity (a,b) in KxK
    types=set()
    for s in S:
        for a in range(K):
            for b in range(K):
                v=[0]*(K*K)
                for (x,y) in s:
                    v[((x+a)%K)*K+((y+b)%K)]+=1
                types.add(tuple(v))
    types=sorted(types)
    cap=[capfun(i,j) for i in range(K) for j in range(K)]
    # dual: min cap.y s.t. sum_i v_i y_i >=1 for all types, y>=0
    import itertools
    n=K*K
    best=1e18; besty=None
    # enumerate subsets of size n from types + nonneg constraints
    rows=[list(t) for t in types]
    for i in range(n):
        e=[0]*n; e[i]=1; rows.append(e)  # y_i>=0 as constraint sum>=0 -> use as tight constraint y_i=0
    idx=list(range(len(rows)))
    # too many combos if len(rows) big; for K=2 it's small
    cnt=0
    for comb in itertools.combinations(range(len(rows)),n):
        A=[rows[c] for c in comb]
        # solve A^T y = 1  -> A y = ones (since constraint sum_i A[j][i] y_i = 1)
        # use Gaussian elimination on matrix A (n x n) with rhs 1
        M=[row[:]+[1.0] for row in A]
        ok=True
        for c in range(n):
            p=None
            for r in range(c,n):
                if abs(M[r][c])>1e-9: p=r;break
            if p is None: ok=False;break
            M[c],M[p]=M[p],M[c]
            pv=M[c][c]
            for j in range(c,n+1): M[c][j]/=pv
            for r in range(n):
                if r!=c and abs(M[r][c])>1e-12:
                    f=M[r][c]
                    for j in range(c,n+1): M[r][j]-=f*M[c][j]
        if not ok: continue
        y=[M[i][n] for i in range(n)]
        if any(v<-1e-9 for v in y): continue
        # check feasibility of dual for all types
        good=True
        for t in types:
            if sum(t[i]*y[i] for i in range(n))<1-1e-9: good=False;break
        if not good: continue
        val=sum(cap[i]*y[i] for i in range(n))
        if val<best: best=val; besty=y
    return best,besty,len(types)
def cap2(i,j):
    return (24 if i==0 else 23)*(24 if j==0 else 23)
b,by,nt=lp_bound(None,cap2,2)
print("K=2 bound",b,"types",nt)
