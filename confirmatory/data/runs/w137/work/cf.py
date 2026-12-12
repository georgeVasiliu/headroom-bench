import numpy as np, random
N=650
n=[0]*(N+1)
for d in range(1,N+1): n[d]=N//d
C=np.zeros((N+1,N+1),dtype=np.int64)
from math import gcd
for i in range(1,N+1):
    for j in range(1,N+1):
        g=gcd(i,j); s=0
        for d in range(1,g+1):
            if g%d==0: s+= n[d]-max(i,j)//d+1
        C[i,j]=s
def E(x):
    x=[0]+x; e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; e+=t*t
    return e
random.seed(3)
x=[random.choice([1,-1]) for _ in range(N)]
v=np.array([0]+x,dtype=np.int64)
print("E",E(x),"quad",int(v@C@v))
ev=np.linalg.eigvalsh(C[1:,1:].astype(float))
print("lmin",ev[0],"bound",650*ev[0])
