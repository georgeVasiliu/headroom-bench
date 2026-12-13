import random
def E(a):
    n=len(a); s=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k)); s+=c*c
    return s
random.seed(3)
n=178; m=89
for t in range(2):
    p=[random.choice([1,-1]) for _ in range(m)]
    # skew: a_{n+1-i} = (-1)^i a_i  (1-indexed)
    a=[0]*n
    for i in range(1,n+1):
        if i<=m: a[i-1]=p[i-1]
        else:
            # i>m: n+1-i < m+1 so a_{n+1-i}=p[n-i]
            j=n+1-i   # 1..m
            a[i-1]=((-1)**j)*p[j-1]
    # check relation a_{n+1-i}=(-1)^i a_i
    ok=all(a[n-i]==((-1)**i)*a[i-1] for i in range(1,n+1))
    Ep=sum((sum(p[i]*p[i+k] for i in range(m-k)))**2 for k in range(1,m))
    print("skew ok",ok,"E",E(a),"pred",m+4*Ep)
    C=[sum(a[i]*a[i+k] for i in range(n-k)) for k in range(1,n)]
    print("odd C", C[0::2][:10], "all |C_odd|", set(abs(C[k]) for k in range(0,n-1,2)))
