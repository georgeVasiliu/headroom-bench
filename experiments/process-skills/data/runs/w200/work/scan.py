import numpy as np, itertools, time
N=178
def Eof(a):
    a=np.asarray(a,dtype=np.int32)
    c=np.correlate(a,a,'full')[N-1:]  # lags 0..N-1
    return int(np.sum(c[1:].astype(np.int64)**2))
def primes(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return [int(x) for x in np.nonzero(s)[0]]
def legendre(p):
    q=np.zeros(p,dtype=np.int32); q[0]=1
    for x in range(1,p):
        q[x]= 1 if pow(x,(p-1)//2,p)==1 else -1
    return q
best=(10**9,None)
def consider(a,tag,cyclic=True):
    global best
    a=np.asarray(a,dtype=np.int32); L=len(a)
    if L<N: return
    offs = range(L) if cyclic else range(L-N+1)
    for o in offs:
        w=np.take(a,np.arange(o,o+N),mode='wrap')
        e=Eof(w)
        if e<best[0]:
            best=(e,(tag,o)); print("E",e,tag,o,flush=True)
t0=time.time()
P=primes(600)
# Legendre windows
for p in P:
    if p>=N: consider(legendre(p),('leg',p))
# Jacobi
for i,p in enumerate(P):
    for q in P[i+1:]:
        v=p*q
        if v>420: break
        if v<N: continue
        a=np.array([1 if (pow(x,(p-1)//2,p) if x%p else 0)==1 else -1 for x in range(v)],dtype=np.int32)
        # jacobi symbol (x/pq)
        jac=np.ones(v,dtype=np.int32)
        for x in range(1,v):
            sp = 1 if pow(x%p,(p-1)//2,p)==1 else -1
            sq = 1 if pow(x%q,(q-1)//2,q)==1 else -1
            jac[x]=sp*sq
        consider(jac,('jac',p,q),cyclic=False)
# m-sequences period 255
def mseq(n,taps):
    st=[1]*n; out=[]
    for _ in range((1<<n)-1):
        out.append(st[-1]); fb=0
        for t in taps: fb^=st[t]
        st=[fb]+st[:-1]
    return np.array([1 if b==0 else -1 for b in out],dtype=np.int32)
for taps in [(0,3),(0,4),(0,5),(0,7),(0,1,2,7)]:
    try:
        m=mseq(8,taps); consider(m,('m8',taps))
    except Exception as e: pass
# twin prime
for i in range(len(P)-1):
    p,q=P[i],P[i+1]
    if q-p==2 and p*q<=500 and p*q>=N:
        v=p*q
        jac=np.ones(v,dtype=np.int32)
        for x in range(1,v):
            sp=1 if pow(x%p,(p-1)//2,p)==1 else -1
            sq=1 if pow(x%q,(q-1)//2,q)==1 else -1
            jac[x]=sp*sq
        consider(jac,('twin',p,q),cyclic=False)
print("BEST",best,"time",time.time()-t0)
