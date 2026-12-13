import numpy as np, random, math, time
N=650
# smallest prime factor
spf=list(range(N+1))
for i in range(2,int(N**0.5)+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j: spf[j]=i
primes=[p for p in range(2,N+1) if spf[p]==p]
w=np.zeros(N+1); 
for m in range(1,N+1): w[m]=N//m
# indicator vectors Ip[n]=1 if v_p(n) odd
Ips={}
for p in primes:
    v=np.zeros(N+1,dtype=np.int8)
    pk=p
    while pk<=N:
        v[pk::pk]+=1   # count multiplicity
        pk*=p
    Ips[p]=(v%2).astype(np.float64)
def chi_from_signs(sgn):
    c=np.zeros(N+1); c[1]=1.0
    for n in range(2,N+1):
        c[n]=c[n//spf[n]]*sgn[spf[n]]
    return c
sgn={p:1 for p in primes}
best=None
t0=time.time()
rng=random.Random(12345)
for restart in range(40):
    sgn={p:rng.choice([1,-1]) for p in primes}
    c=chi_from_signs(sgn)
    A=np.cumsum(c); E=float(np.dot(w,A*A))
    T=200.0
    it=0
    while it<20000:
        it+=1
        p=primes[rng.randrange(len(primes))]
        Ip=Ips[p]
        B=np.cumsum(c*Ip)
        dE=-4*float(np.dot(w,A*B))+4*float(np.dot(w,B*B))
        if dE<0 or rng.random()<math.exp(-dE/T):
            c-=2*c*Ip
            A-=2*B
            E+=dE
            sgn[p]*=-1
        T*=0.9995
        if T<0.5: T=0.5
    if best is None or E<best[0]:
        best=(E,dict(sgn))
        print("restart",restart,"E",E,flush=True)
print("best",best[0])
sgn=best[1]
c=chi_from_signs(sgn)
print("check E", float(np.dot(w,np.cumsum(c)**2)))
x=[0]+[1 if c[n]>0 else -1 for n in range(1,N+1)]
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
print("direct E",energy(x))
np.save("best_mult.npy",np.array(x[1:]))
print("".join('+' if v>0 else '-' for v in x[1:]))
