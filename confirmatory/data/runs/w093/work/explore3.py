import numpy as np
N=650
def energy_parts(x):
    x=np.asarray(x,dtype=np.int64); E=0; parts=[]
    for d in range(1,N+1):
        s=np.cumsum(x[d-1::d]); e=int((s*s).sum()); parts.append(e); E+=e
    return E,parts
def w(m): return N//m
# lower bound
lb=sum(-(-(N//d)//2) for d in range(1,N+1))
print("parity LB",lb)
def leg(i,q): 
    r=i%q
    if r==0: return 0
    return 1 if pow(r,(q-1)//2,q)==1 else -1
primes=[p for p in range(2,N+1) if all(p%k for k in range(2,int(p**0.5)+1))]
print("num primes",len(primes))
def build(sv):
    x=np.ones(N+1,dtype=np.int64)
    for i in range(2,N+1):
        # spf
        pass
    spf=list(range(N+1))
    for p in primes:
        for j in range(p,N+1,p):
            if spf[j]==j: spf[j]=p
    for i in range(2,N+1):
        x[i]=x[i//spf[i]]*sv[spf[i]]
    return x[1:]
def Ev(sv):
    x=build(sv)
    P=np.cumsum(x)
    m=np.arange(1,N+1)
    return int((P*P*(N//m)).sum())
sv={p:1 for p in primes}
sv[2]=-1
for q in [3,5,7,11,13]:
    for p in primes:
        if p==2: sv[p]=-1
        else:
            v=leg(p,q); sv[p]= v if v!=0 else 1
    print("q",q,"E",Ev(sv))
# local search on multiplicative class
rng=np.random.default_rng(7)
bestall=None
for trial in range(30):
    sv={p:(1 if rng.random()<0.5 else -1) for p in primes}
    cur=Ev(sv)
    improved=True
    while improved:
        improved=False
        order=list(primes); rng.shuffle(order)
        for p in order:
            sv[p]=-sv[p]; e=Ev(sv)
            if e<cur: cur=e; improved=True
            else: sv[p]=-sv[p]
    if bestall is None or cur<bestall[0]: bestall=(cur,dict(sv))
print("best multiplicative local",bestall[0])
x=build(bestall[1]); E,parts=energy_parts(x)
print("check E",E)
print("parts d=1..30",parts[:30])
print("sum parts for d>50",sum(parts[50:]))
