import numpy as np, time
N=650
spf=np.zeros(N+1,dtype=np.int64)
for i in range(2,N+1):
    if spf[i]==0:
        for j in range(i,N+1,i):
            if spf[j]==0: spf[j]=i
primes=[i for i in range(2,N+1) if spf[i]==i]
print("num primes",len(primes))
# multiples of p
mult={p:[n for n in range(p,N+1,p)] for p in primes}
def build(sgn):
    f=np.ones(N+1,dtype=np.int64)
    for n in range(2,N+1):
        p=spf[n]; f[n]=f[n//p]*sgn[p]
    return f
def Eof(f):
    P=0;E=0
    for m in range(1,N+1):
        P+=f[m]; E+=(N//m)*P*P
    return E
rng=np.random.default_rng(0)
t0=time.time(); best=None
for t in range(300):
    sgn={p:int(rng.choice([-1,1])) for p in primes}
    f=build(sgn); e=Eof(f)
    improved=True
    while improved:
        improved=False
        order=list(primes); rng.shuffle(order)
        for p in order:
            for n in mult[p]: f[n]=-f[n]
            sgn[p]=-sgn[p]
            e2=Eof(f)
            if e2<e: e=e2; improved=True
            else:
                for n in mult[p]: f[n]=-f[n]
                sgn[p]=-sgn[p]
    if best is None or e<best[0]: best=(e,f.copy()); print(t,e,time.time()-t0,flush=True)
print("BEST mult",best[0])
np.save('best_mult.npy',best[1])
