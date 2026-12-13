import math, random
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; E+=t*t
    return E
# lower bound
lb=sum(-(-(N//d)//2) for d in range(1,N+1))
print("LB",lb)
def rudinshapiro(n):
    c=0
    s=bin(n)[2:]
    for i in range(len(s)-1):
        if s[i:i+2]=='11': c+=1
    return (-1)**c
print("rudin",energy([rudinshapiro(i) for i in range(1,N+1)]))
def paper(n):
    # paperfolding: (-1)^{v2((n+1))}... use regular paperfolding seq: t(n) = (-1)^{...}
    # simple: folding sequence f(n) = 1 if bin(n) has odd number of 0-runs? skip
    return 1
# Legendre symbol
for p in [641,647,653,659]:
    ls=[]
    ok=True
    for i in range(1,N+1):
        r=pow(i%p,(p-1)//2,p)
        if r==0: ls.append(1)
        elif r==1: ls.append(1)
        else: ls.append(-1)
    print("legendre",p,energy(ls))
best=None
for k in range(1,4000):
    a=k/10000.0
    x=[1 if math.floor(i*a)%2==0 else -1 for i in range(1,N+1)]
    e=energy(x)
    if best is None or e<best[0]: best=(e,a)
print("best rot",best)
# two-slope / quadratic rotation
best2=None
for k in range(1,2000):
    a=k/10000.0
    x=[1 if math.floor(i*a+0.5)%2==0 else -1 for i in range(1,N+1)]
    e=energy(x)
    if best2 is None or e<best2[0]: best2=(e,a)
print("best rot2",best2)
