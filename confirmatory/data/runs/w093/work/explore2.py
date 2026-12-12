import numpy as np
N=650
def energy(x):
    x=np.asarray(x,dtype=np.int64); E=0
    for d in range(1,N+1):
        s=np.cumsum(x[d-1::d]); E+=int((s*s).sum())
    return E
def s2(i): return bin(i).count('1')
tm=np.array([1 if s2(i)%2==0 else -1 for i in range(1,N+1)])
print("thue-morse E",energy(tm))
# Liouville
def liouville(n):
    spf=list(range(n+1))
    for i in range(2,int(n**0.5)+1):
        if spf[i]==i:
            for j in range(i*i,n+1,i):
                if spf[j]==j: spf[j]=i
    lam=[1]*(n+1)
    for i in range(2,n+1):
        p=spf[i]; lam[i]=-lam[i//p]
    return np.array(lam[1:])
print("liouville E",energy(liouville(N)))
# multiplicative extension of Legendre symbol (i|q) for odd i, x_2 = -1
def leg(i,q): 
    return 1 if pow(i%q,(q-1)//2,q)==1 else (-1 if i%q else 0)
def mult_from_primes(primes_val,n):
    x=[1]*(n+1)
    for i in range(2,n+1):
        # smallest prime factor
        for p in range(2,i+1):
            if i%p==0: break
        x[i]=x[i//p]*primes_val.get(p,1)
    return np.array(x[1:])
best=None
for q in [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53]:
    pv={}
    for p in range(2,N+1):
        if p==2: pv[p]=-1
        else:
            # is p prime
            if all(p%k for k in range(2,int(p**0.5)+1)):
                pv[p]=leg(p,q) if leg(p,q)!=0 else 1
    x=mult_from_primes(pv,N)
    e=energy(x)
    if best is None or e<best[0]: best=(e,'leg%d'%q)
    print("leg mult q=%d E=%d"%(q,e))
# C eigen
A=np.zeros((N,N))
for d in range(1,N+1):
    A[np.arange(d,N+1,d)-1,d-1]=1
C=A.T@A
w,V=np.linalg.eigh(C)
print("small eigs",w[:8])
for k in range(8):
    v=V[:,k]; s=np.sign(v); s[s==0]=1
    print("eigvec",k,"w=%.5f"%w[k],"E(sign)=%d"%energy(s))
# greedy walk-minimizing alternating
print("best struct so far",best)
