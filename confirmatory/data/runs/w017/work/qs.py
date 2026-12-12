import itertools
def E(a):
    n=len(a); e=0
    for k in range(1,n):
        c=0
        for i in range(n-k): c+=a[i]*a[i+k]
        e+=c*c
    return e
for n in [8,10,12,14,16]:
    best=(10**9,None); bestq=(10**9,None)
    for mask in range(1<<n):
        a=[1 if (mask>>i)&1 else -1 for i in range(n)]
        e=E(a)
        if e<best[0]: best=(e,a)
    h=n//2
    for mask in range(1<<h):
        a=[0]*n
        for i in range(h):
            a[i]=1 if (mask>>i)&1 else -1
        for i in range(h):
            a[n-1-i]=((-1)**i)*a[i]
        e=E(a)
        if e<bestq[0]: bestq=(e,a)
    print(n,"global best",best[0],"F=%.2f"%(n*n/(2*best[0])),"quasi best",bestq[0],"F=%.2f"%(n*n/(2*bestq[0])))
