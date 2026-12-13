import itertools, math
N=178
def E(a):
    n=len(a); s=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k)); s+=c*c
    return s
def legendre(p):
    q=[1 if pow(x,(p-1)//2,p)==1 else -1 for x in range(1,p)]
    return [1]+q  # a_1 = 1 for x=0
best=(10**18,None)
for p in [179,181,173,167,191,193]:
    L=legendre(p)
    if p>=N:
        for rot in range(p):
            s=(L[rot:]+L[:rot])[:N]
            e=E(s)
            if e<best[0]: best=(e,(p,rot))
        # also last N
        for rot in range(p):
            s=(L[rot:]+L[:rot])[p-N:]
            e=E(s)
            if e<best[0]: best=(e,(p,rot,'tail'))
print(best)
