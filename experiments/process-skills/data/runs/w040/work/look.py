import random
N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        s=0
        for i in range(d,N+1,d):
            s+=x[i-1]
            tot+=s*s
    return tot
def rnd():
    return [random.choice([1,-1]) for _ in range(N)]
# alternating
alt=[(-1)**(i+1) for i in range(N)]
print("alt",E(alt))
# liouville
def sieve(n):
    lam=[1]*(n+1)
    spf=list(range(n+1))
    for i in range(2,int(n**0.5)+1):
        if spf[i]==i:
            for j in range(i*i,n+1,i):
                if spf[j]==j: spf[j]=i
    return spf
spf=sieve(N)
lam=[0]*(N+1)
lam[1]=1
for n in range(2,N+1):
    p=spf[n]; m=n//p
    lam[n]=-lam[m] if (m%p) else lam[m]
lx=[lam[n] for n in range(1,N+1)]
print("liouville",E(lx))
print("random avg", sum(E(rnd()) for _ in range(3))/3)
# multiplicative objective from prime signs
primes=[n for n in range(2,N+1) if spf[n]==n]
def build(signs):
    x=[1]*(N+1)
    for n in range(2,N+1):
        p=spf[n]; m=n//p
        x[n]=signs[p]*x[m]
    return x
def obj(signs):
    x=build(signs)
    T=0; tot=0
    for m in range(1,N+1):
        T+=x[m]
        tot+=T*T*(N//m)
    return tot
signs={p:-1 for p in primes}
print("all -1 mult", obj(signs), E(build(signs)[1:]))
