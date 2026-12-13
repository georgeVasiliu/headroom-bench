import math
def isprime(x):
    if x<2: return False
    for d in range(2,int(x**.5)+1):
        if x%d==0: return False
    return True
def legendre(p):
    # returns list L[i] for i=0..p-1 : (i/p) with 0 -> +1
    qr=set((i*i)%p for i in range(1,p))
    L=[]
    for i in range(p):
        if i==0: L.append(1)
        elif i in qr: L.append(1)
        else: L.append(-1)
    return L
def energy(a):
    n=len(a);E=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k))
        E+=c*c
    return E
best={}
for p in [179,181,177,173,191]:
    if not isprime(p): continue
    L=legendre(p)
    bb=None
    for r in range(p):
        a=[L[(i+r)%p] for i in range(178)]
        E=energy(a)
        if bb is None or E<bb[0]: bb=(E,r)
    print(p,"best E",bb, "F", 178*178/(2*bb[0]))
