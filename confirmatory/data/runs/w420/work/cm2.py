import numpy as np, time
T0=time.time()
N=650
c=np.array([N//m for m in range(1,N+1)],dtype=np.int64)
def energy_np(x):
    tot=0
    for d in range(1,N+1):
        cs=np.cumsum(x[d-1::d]); tot+=int(np.sum(cs*cs))
    return tot
s=''.join(ch for ch in open('solution.txt').read() if ch in '+-')
x0=np.array([1 if ch=='+' else -1 for ch in s],dtype=np.int64)
BEST=[energy_np(x0),x0.copy()]
print("start",BEST[0],flush=True)
primes=[]
for n in range(2,N+1):
    if all(n%p for p in primes if p*p<=n): primes.append(n)
P=len(primes)
Pm=np.zeros((P,N),dtype=np.int64)
for i,p in enumerate(primes):
    for n in range(p,N+1,p):
        e=0;t=n
        while t%p==0: t//=p;e+=1
        Pm[i,n-1]=e%2
rng=np.random.default_rng(int(T0*1000)%99991)
def build(a): return 1-2*((a@Pm)%2)
def desc(a):
    x=build(a); S=np.cumsum(x); E=int(np.sum(c*S*S))
    while True:
        T=np.cumsum(Pm*x[None,:],axis=1)
        dl=4*((T*T)@c - T@(c*S))
        i=int(np.argmin(dl))
        if dl[i]>=0: break
        a[i]^=1; x=build(a); S=np.cumsum(x); E=int(np.sum(c*S*S))
    return a,E,x
def offer(x):
    E=energy_np(x)
    if E<BEST[0]:
        BEST[0]=E; BEST[1]=x.copy()
        open('solution.txt','w').write(''.join('+' if v==1 else '-' for v in x)+'\n')
        print("  *",E,round(time.time()-T0,1),flush=True)
# warm start from current best: project onto cm
a=np.array([1 if x0[p-1]==-1 else 0 for p in primes],dtype=np.int64)
a,E,x=desc(a); offer(x)
best=[E,a.copy()]
mb=np.load('mult_best.npy').astype(np.int64)
a2=np.array([1 if mb[p-1]==-1 else 0 for p in primes],dtype=np.int64)
a2,E2,x2=desc(a2); offer(x2)
if E2<best[0]: best=[E2,a2.copy()]
t_end=T0+17
while time.time()<t_end:
    r=rng.random()
    if r<0.25: a=rng.integers(0,2,P)
    else:
        a=best[1].copy(); idx=rng.choice(P,rng.integers(1,4),replace=False); a[idx]^=1
    a,E,x=desc(a)
    if E<best[0]: best=[E,a.copy()]; print(" cm",E,flush=True); offer(x)
print("FINAL",BEST[0],flush=True)
