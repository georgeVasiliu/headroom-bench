import numpy as np
N=650
def energy(x):  # x: array of +-1, length N (index 0..N-1 = x_1..x_N)
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d-1,N,d):
            t+=x[i]
            E+=t*t
    return E
LB=sum(-(-((N//d))//2) for d in range(1,N+1))
print("LB",LB, "score", 10**9//LB)
rng=np.random.default_rng(0)
best=None
for k in range(20):
    x=rng.choice([-1,1],N)
    E=energy(x)
    if best is None or E<best[0]: best=(E,x.copy())
print("random best",best[0],"score",10**9//best[0])
alt=np.array([1 if i%2==0 else -1 for i in range(N)])
print("alt",energy(alt))
# pattern ++--
x=np.array([1 if (i//2)%2==0 else -1 for i in range(N)])
print("++--",energy(x))
# Liouville-ish: x_n = (-1)^{Omega(n)}
import sympy
