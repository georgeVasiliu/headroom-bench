import random
N=650
primes=[]
sieve=[True]*(N+1)
for i in range(2,N+1):
    if sieve[i]:
        primes.append(i)
        for j in range(i*i,N+1,i): sieve[j]=False
print(len(primes),primes[-5:])
w=[0]*(N+1)
for m in range(1,N+1): w[m]=N//m
# factor each n into prime index list
fac=[[] for _ in range(N+1)]
for n in range(2,N+1):
    t=n
    for p in primes:
        if p*p>t: break
        while t%p==0:
            fac[n].append(p); t//=p
    if t>1: fac[n].append(t)
pidx={p:i for i,p in enumerate(primes)}
fac=[ [pidx[p] for p in f] for f in fac]
def ev(signs):
    M=0;E=0
    x=[1]*(N+1)
    for n in range(1,N+1):
        v=1
        for i in fac[n]: v*=signs[i]
        x[n]=v
        M+=v
        E+=w[n]*M*M
    return E
best=None
def sa(signs,iters=20000,T0=50.0,T1=0.05):
    cur=ev(signs)
    bestloc=cur;bs=signs[:]
    k=len(signs)
    for it in range(iters):
        T=T0*(T1/T0)**(it/iters)
        i=random.randrange(k)
        signs[i]=-signs[i]
        new=ev(signs)
        d=new-cur
        if d<=0 or random.random()<pow(2.718281828,-d/T):
            cur=new
            if cur<bestloc: bestloc=cur;bs=signs[:]
        else:
            signs[i]=-signs[i]
    return bestloc,bs
bestall=None
random.seed(12345)
for trial in range(15):
    signs=[random.choice([1,-1]) for _ in primes]
    b,bs=sa(signs,8000)
    if bestall is None or b<bestall[0]:
        bestall=(b,bs)
    print(trial,b,bestall[0])
b,bs=bestall
print("best",b)
print(bs)
