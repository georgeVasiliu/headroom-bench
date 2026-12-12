import numpy as np, time
N=650
primes=[]
for n in range(2,N+1):
    if all(n%p for p in primes if p*p<=n): primes.append(n)
P=len(primes); print("primes",P)
# P matrix: parity of valuation
Pm=np.zeros((P,N),dtype=np.int64)
Dm=np.zeros((P,N),dtype=np.int64)
for i,p in enumerate(primes):
    for n in range(p,N+1,p):
        e=0; t=n
        while t%p==0: t//=p; e+=1
        Pm[i,n-1]=e%2; Dm[i,n-1]=1
c=np.array([N//m for m in range(1,N+1)],dtype=np.int64)
def build(a):
    x=(-1)**((a@Pm)%2)
    return x
def Eof(x):
    S=np.cumsum(x)
    return int(np.sum(c*S*S))
def Tmat(x):
    return np.cumsum(Dm*x[None,:],axis=1)
def deltas(x,S,T):
    return 4*((T*T)@c - T@(c*S))
def descent(a, verbose=False):
    x=build(a); S=np.cumsum(x); E=Eof(x)
    while True:
        T=Tmat(x)
        dl=deltas(x,S,T)
        i=int(np.argmin(dl)); d0=int(dl[i])
        if d0>=0: break
        a[i]^=1
        x=build(a); S=np.cumsum(x); E=Eof(x)
    return a,E,x
rng=np.random.default_rng(0)
t0=time.time()
best=None
for trial in range(5):
    a=rng.integers(0,2,P)
    a,E,x=descent(a)
    if best is None or E<best[0]: best=(E,a.copy(),x.copy())
    print(trial,E,"t",round(time.time()-t0,2),flush=True)
print("best mult",best[0])
np.save('mult_best.npy',best[2])
