import random
N=178
def E(a):
    n=len(a); e=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k)); e+=c*c
    return e
best=None; bestE=10**9
for t in range(2000):
    m=179
    b=[0]*m
    for i in range(m//2+1):
        b[i]=random.choice((1,-1))
    for i in range(m//2+1,m):
        b[i]=-b[m-1-i]*(-1)**(i-(m-1-i))  # placeholder
    # proper skew: b[i]*b[m-1-i] = -(-1)**(m-1-2i)?  use standard: a_{n+1-i}=(-1)^(i+1)a_i (1-indexed)
    for i in range(1,m+1):
        j=m+1-i
        if j>i:
            b[j-1]=((-1)**(i+1))*b[i-1]
    # check odd correlations zero
    c1=sum(b[i]*b[i+1] for i in range(m-1))
    d=b[:89]+b[90:]
    e=E(d)
    if e<bestE: bestE=e; best=d
print("skew delete-middle best E over 2000:",bestE, "random-typical 15753")
