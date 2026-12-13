import random
def E(a):
    n=len(a); s=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k)); s+=c*c
    return s
# verify rotation invariance and parity
random.seed(1)
for t in range(3):
    n=178
    a=[random.choice([1,-1]) for _ in range(n)]
    print(E(a), E(a[1:]+a[:1]), E(a[::-1]))
