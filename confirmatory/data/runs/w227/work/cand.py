import itertools, random

N=20
def score(L):
    n=len(L)
    pos=[[0]*n for _ in range(n)]
    for r in range(n):
        for c in range(n):
            pos[r][L[r][c]]=c
    cnt=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]; p=pos[r2]
            for c1 in range(n):
                c2=p[a[c1]]
                if c2>c1 and a[c2]==b[c1]:
                    cnt+=1
    return cnt

def latin_from(f,n):
    L=[[f(r,c) for c in range(n)] for r in range(n)]
    # check
    for r in range(n):
        assert len(set(L[r]))==n, ("row",r)
    for c in range(n):
        assert len(set(L[r][c] for r in range(n)))==n, ("col",c)
    return L

# cyclic Z_20
cyc=latin_from(lambda r,c:(r+c)%20,20)
print("cyclic Z20:",score(cyc))

# D_20
def dmul(a,b):
    # a,b in 0..19: 0..9 -> r^i ; 10..19 -> r^(i-10) s
    if a<10 and b<10: return (a+b)%10
    if a<10 and b>=10: return 10+((a+(b-10))%10)
    if a>=10 and b<10: return 10+(((a-10)-b)%10)
    return ((a-10)-(b-10))%10
D=latin_from(lambda r,c:dmul(r,c),20)
print("D20:",score(D))

# K4 x Z5 : rows (p in Z2^2, i in Z5)
def k4z5(r,c):
    p,i=divmod(r,5); q,j=divmod(c,5)
    return (p^q)*5+((i+j)%5)
print("K4xZ5:",score(latin_from(k4z5,20)))

# Z2 x Z10
def z2z10(r,c):
    a,i=divmod(r,10); b,j=divmod(c,10)
    return ((a^b))*10+((i+j)%10)
print("Z2xZ10:",score(latin_from(z2z10,20)))

# semidirect family: rows (i,eps) i in Z10, eps in 0,1 ; L = (i + s(eps,delta)*j + t(eps,delta), eps+delta)
best=(-1,None)
for svals in itertools.product([1,3,7,9],repeat=4):
    for tvals in [ (0,0,0,0) ]:
        def f(r,c,svals=svals):
            i,eps=divmod(r,2); j,delta=divmod(c,2)
            s=svals[eps*2+delta]
            return ((i+s*j)%10)*2+((eps+delta)%2)
        try:
            L=latin_from(f,20)
        except AssertionError:
            continue
        sc=score(L)
        if sc>best[0]: best=(sc,svals)
print("semidirect s-family best:",best)
