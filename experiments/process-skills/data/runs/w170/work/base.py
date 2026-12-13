import random, math
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]
            E+=t*t
    return E
lb=sum((N//d+1)//2 for d in range(1,N+1))
print("lower bound",lb)
def mk(f): return [0]+[f(i) for i in range(1,N+1)]
alt=mk(lambda i: 1 if i%2 else -1)
print("alt",energy(alt))
tm=mk(lambda i: 1 if bin(i).count('1')%2==0 else -1)
print("thue-morse",energy(tm))
def rudin(i):
    # Rudin-Shapiro: a(n)=(-1)^{number of '11' in binary}
    return 1 if bin(i).count('11')%2==0 else -1
print("rudin-shapiro",energy(mk(rudin)))
# paperfolding-ish: regular paperfolding
def paper(n):
    # r(n) = (-1)^{...}; use folding sequence via recurrence
    pass
# Legendre symbol
def leg(p):
    return [0]+[(1 if (pow(i%p,(p-1)//2,p)==1) else (-1 if i%p!=0 else 1)) for i in range(1,N+1)]
for p in [647,643,641,653,1009,1301]:
    print("legendre",p,energy(leg(p)))
random.seed(1)
best=10**9
for _ in range(20):
    r=mk(lambda i: random.choice([1,-1]))
    e=energy(r); best=min(best,e)
print("random best of 20",best)
for pat in [[1,-1,1,-1],[1,-1,-1,1],[1,1,-1,-1],[1,-1,1,1,-1,-1,-1,1]]:
    p=len(pat)
    s=mk(lambda i: pat[(i-1)%p])
    print("periodic",pat,energy(s))
