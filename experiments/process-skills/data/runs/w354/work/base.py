import numpy as np
N=650
def E(x):
    x=np.asarray(x,dtype=np.int64)
    tot=0
    for d in range(1,N+1):
        s=np.cumsum(x[d-1::d])
        tot+=int((s*s).sum())
    return tot

def liouville(n):
    lam=np.ones(n+1,dtype=np.int64)
    spf=list(range(n+1))
    # compute Omega
    Om=np.zeros(n+1,dtype=np.int64)
    for p in range(2,n+1):
        if Om[p]==0 and all(p%q for q in range(2,int(p**0.5)+1)):
            pass
    # simple sieve of Omega
    Om=np.zeros(n+1,dtype=np.int64)
    for p in range(2,n+1):
        if Om[p]==0:
            # p prime (since Om[p]==0 only for primes and 1)
            pk=p
            while pk<=n:
                for m in range(pk,n+1,pk):
                    Om[m]+=1
                pk*=p
    return [1]+[(-1)**Om[i] for i in range(1,n+1)]

rng=np.random.default_rng(1)
xr=[1 if v>0 else -1 for v in rng.integers(0,2,N)*2-1]
print("random", E(xr))
alt=[1 if i%2==1 else -1 for i in range(1,N+1)]
print("alt",E(alt))
lam=liouville(N)
print("liouville",E(lam[1:]))
# summatory liouville profile
L=np.cumsum(lam[1:])
print("L max abs",np.abs(L).max(), "sum floor(650/m)L^2 =", int(sum((N//m)*L[m-1]**2 for m in range(1,N+1))))
print("min possible (all odd=1,even=0):", sum((N//m) for m in range(1,N+1,2)))
# min eigenvalue of A
A=np.zeros((N,N),dtype=float)
for d in range(1,N+1):
    idx=np.arange(d,N+1,d)
    for a in idx:
        for b in idx:
            if b>=a: A[a-1,b-1]+= (N//d - b//d +1)
A=A+np.triu(A,1).T
w=np.linalg.eigvalsh(A)
print("lambda min",w[0],"continuous LB",650*w[0],"max",w[-1])
