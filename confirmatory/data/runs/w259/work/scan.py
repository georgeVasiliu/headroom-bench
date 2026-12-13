import math
N=650
def E(x):
    x=[0]+x
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; e+=t*t
    return e
best=(10**18,None)
# rotation sequences x_n = +1 if frac(n*a) in [0,1/2)
from fractions import Fraction
res=[]
for q in range(2,400):
    for p in range(1,q):
        if math.gcd(p,q)!=1: continue
        a=Fraction(p,q)
        x=[]
        for n in range(1,N+1):
            f=(n*p)%q
            x.append(1 if 2*f<q else -1)
        e=E(x)
        res.append((e,p,q))
res.sort()
print(res[:15])
