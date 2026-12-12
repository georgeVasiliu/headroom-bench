import sys, math, random
N=650
def E_of(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            E+=t*t
    return E
def show(name,x):
    print(name, E_of(x))
n=N
# random
random.seed(1)
show("random",[random.choice([1,-1]) for _ in range(n)])
show("alternating",[1 if i%2==0 else -1 for i in range(n)])
# Thue-Morse
def tm(i):
    return 1 if bin(i).count('1')%2==0 else -1
show("thue-morse",[tm(i) for i in range(n)])
# Liouville
def liou(i):
    c=0;m=i;p=2
    while p*p<=m:
        while m%p==0:
            m//=p;c+=1
        p+=1
    if m>1: c+=1
    return 1 if c%2==0 else -1
show("liouville",[liou(i) for i in range(1,n+1)])
# Mobius-like: (-1)^Omega with Omega counting with multiplicity = liouville
# Legendre symbol for primes
def sieve(P):
    s=[True]*(P+1); s[0]=s[1]=False
    for i in range(2,int(P**0.5)+1):
        if s[i]:
            for j in range(i*i,P+1,i): s[j]=False
    return [i for i in range(2,P+1) if s[i]]
primes=sieve(2000)
def leg(n,p):
    if n%p==0: return 0
    r=pow(n,(p-1)//2,p)
    return 1 if r==1 else -1
best=None
for p in primes:
    if p>n:
        x=[leg(i,p) for i in range(1,n+1)]
        if 0 in x: continue
        e=E_of(x)
        if best is None or e<best[0]: best=(e,p)
print("best legendre",best)
