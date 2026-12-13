import numpy as np, time
T0=time.time()
N=650
A=np.load('A.npy'); diag=np.diag(A).copy(); Af=A.astype(np.float64)
c=np.array([N//m for m in range(1,N+1)],dtype=np.int64)
def energy_np(x):
    tot=0
    for d in range(1,N+1):
        cs=np.cumsum(x[d-1::d]); tot+=int(np.sum(cs*cs))
    return tot
BEST=[10**9,None]
def offer(x,E=None):
    if E is None: E=energy_np(x)
    if E<BEST[0]:
        BEST[0]=E; BEST[1]=np.array(x).copy()
        open('solution.txt','w').write(''.join('+' if v==1 else '-' for v in x)+'\n')
        print("  * global",E,"t",round(time.time()-T0,1),flush=True)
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
rng=np.random.default_rng(11)
# ---- phase 1: completely multiplicative ----
def cm_build(a): return 1-2*((a@Pm)%2)
def cm_descent(a):
    x=cm_build(a); E=int(np.sum(c*np.cumsum(x)**2))
    while True:
        S=np.cumsum(x); T=np.cumsum(Pm*x[None,:],axis=1)
        dl=4*((T*T)@c - T@(c*S))
        i=int(np.argmin(dl))
        if dl[i]>=0: break
        a[i]^=1; x=cm_build(a); E=int(np.sum(c*np.cumsum(x)**2))
    return a,E,x
mb=np.load('mult_best.npy').astype(np.int64)
a0=np.array([1 if mb[p-1]==-1 else 0 for p in primes],dtype=np.int64)
a,E,x=cm_descent(a0); cmbest=[E,a.copy(),x.copy()]
print("cm seed",E,flush=True)
t_end=T0+12
while time.time()<t_end:
    if rng.random()<0.4: a=rng.integers(0,2,P)
    else:
        a=cmbest[1].copy(); idx=rng.choice(P,rng.integers(1,5),replace=False); a[idx]^=1
    a,E,x=cm_descent(a)
    if E<cmbest[0]: cmbest=[E,a.copy(),x.copy()]; print(" cm",E,flush=True)
print("cm best",cmbest[0],flush=True)
offer(cmbest[2])
# ---- phase 2: multiplicative on prime powers, true objective ----
Rl=[]
for p in primes:
    e=1; pe=p
    while pe<=N:
        r=np.zeros(N,dtype=np.int64)
        for n in range(pe,N+1,pe):
            t=n;k=0
            while t%p==0: t//=p;k+=1
            if k==e: r[n-1]=1
        Rl.append(r); e+=1; pe*=p
R=np.array(Rl); rows=len(R); Rf=R.astype(np.float64)
print("pp rows",rows,flush=True)
def pp_build(b): return 1-2*((b@R)%2)
def pp_descent(b):
    x=pp_build(b); E=float(x@(Af@x)); X=x[None,:]*(1.0-2.0*Rf)
    while True:
        Y=X@Af; Es=np.einsum('ij,ij->i',X,Y); j=int(np.argmin(Es))
        if Es[j]<E-0.5:
            b[j]^=1; x=pp_build(b); E=Es[j]; X=x[None,:]*(1.0-2.0*Rf)
        else: break
    return b,E,x
apos={p:i for i,p in enumerate(primes)}
b0=[]; 
for p in primes:
    e=1;pe=p
    while pe<=N: b0.append((e*int(cmbest[1][apos[p]]))%2); e+=1;pe*=p
b0=np.array(b0,dtype=np.int64)
b,E,x=pp_descent(b0); ppbest=[E,x.copy(),b.copy()]
print("pp seed",E,flush=True); offer(x)
t_end=time.time()+14; prevb=b
while time.time()<t_end:
    if rng.random()<0.35: b=rng.integers(0,2,rows)
    else:
        b=ppbest[2].copy(); idx=rng.choice(rows,rng.integers(1,6),replace=False); b[idx]^=1
    b,E,x=pp_descent(b)
    if E<ppbest[0]: ppbest=[E,x.copy(),b.copy()]; print(" pp",E,flush=True); offer(x)
print("pp best",ppbest[0],flush=True)
# ---- phase 3: general tabu ----
def tabu(x0,iters,tenure,rng,tlim):
    x=np.array(x0,dtype=np.int64); y=A@x; E=int(x@y)
    tb=np.zeros(N,dtype=np.int64); bE=E; bx=x.copy()
    t0=time.time()
    for it in range(1,iters+1):
        if (it&255)==0 and time.time()-t0>tlim: break
        delta=-4*x*y+4*diag
        allowed=(tb<=it)|((E+delta)<BEST[0])
        dd=np.where(allowed,delta,np.int64(10**15))
        i=int(np.argmin(dd))
        x[i]=-x[i]; y+=2*x[i]*A[:,i]; E+=int(delta[i])
        tb[i]=it+tenure+int(rng.integers(0,tenure))
        if E<bE: bE=E; bx=x.copy()
        if E<BEST[0]: offer(x,E)
    return bE,bx
cur=BEST[1].astype(np.int64)
t0=time.time(); total=26
while time.time()-t0<total:
    e,bx=tabu(cur,150000,15,rng,min(6,total-(time.time()-t0)))
    cur=BEST[1].copy(); idx=rng.choice(N,rng.integers(5,40),replace=False); cur[idx]*=-1
print("FINAL",BEST[0],flush=True)
open('solution.txt','w').write(''.join('+' if v==1 else '-' for v in BEST[1])+'\n')
