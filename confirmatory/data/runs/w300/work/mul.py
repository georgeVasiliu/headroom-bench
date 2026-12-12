import random, sys
N=650
primes=[]
sieve=[True]*(N+1)
for i in range(2,N+1):
    if sieve[i]:
        primes.append(i)
        for j in range(i*i,N+1,i): sieve[j]=False
print(len(primes))
def build(c):
    x=[1]*(N+1)
    for p in primes:
        s=c[p]
        pk=p
        while pk<=N:
            for i in range(pk,N+1,pk):
                x[i]*=s
            pk*=p
    return x
def energy(x):
    E=0
    P=0
    L=[0]*(N+1)
    for m in range(1,N+1):
        P+=x[m]
        L[m]=L[m-1]+P*P
    for d in range(1,N+1):
        E+=L[N//d]
    return E
lam={p:-1 for p in primes}
x=build(lam)
print("liouville", energy(x))
# random completely multiplicative
best=None
for t in range(5):
    c={p:random.choice([1,-1]) for p in primes}
    e=energy(build(c))
    print("rand mult",e)
