import random
def E(a):
    n=len(a); return sum(sum(a[i]*a[i+k] for i in range(n-k))**2 for k in range(1,n))
random.seed(3)
n=178; m=89
for t in range(3):
    p=[random.choice([1,-1]) for _ in range(m)]
    a=p[:]
    for j in range(m+1,n+1):
        i=n+1-j
        a.append(((-1)**i)*a[i-1])
    ok=all(a[n-i]==((-1)**i)*a[i-1] for i in range(1,n+1))
    Ep=sum(sum(p[i]*p[i+k] for i in range(m-k))**2 for k in range(1,m))
    C=[sum(a[i]*a[i+k] for i in range(n-k)) for k in range(1,n)]
    print("ok",ok,"E",E(a),"pred",m+4*Ep, "Codd set",sorted(set(abs(C[k]) for k in range(0,n-1,2)))[:5])
