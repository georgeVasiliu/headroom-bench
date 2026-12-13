import sys
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            E+=t*t
    return E
def show(name,x):
    print(name, energy(x), len(x))
show("alt",[1 if i%2 else -1 for i in range(1,N+1)])
show("alt2",[1 if i%2==0 else -1 for i in range(1,N+1)])
def tm(n):
    return [1 if bin(i).count('1')%2==0 else -1 for i in range(1,n+1)]
show("thue",tm(N))
import random
random.seed(1)
best=None
for _ in range(20):
    x=[random.choice([1,-1]) for _ in range(N)]
    e=energy(x)
    if best is None or e<best[0]: best=(e,x)
print("rand best",best[0])
# legendre-ish: x_i = jacobi symbol? try x_i = chi(i) for quadratic char mod p
def jac(a,p):
    a%=p
    if a==0: return 0
    r=pow(a,(p-1)//2,p)
    return 1 if r==1 else -1
for p in [7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]:
    x=[jac(i,p) for i in range(1,N+1)]
    x=[1 if v>=0 else -1 for v in x]
    show("chi%d"%p,x)
