import numpy as np, time
N=178
def Eof(a):
    a=np.asarray(a,dtype=np.int32)
    c=np.correlate(a,a,'full')[N-1:]
    return int(np.sum(c[1:].astype(np.int64)**2))
def primes(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return [int(x) for x in np.nonzero(s)[0]]
def legvals(p):
    q=np.zeros(p,dtype=np.int32); q[0]=1
    for x in range(1,p): q[x]= 1 if pow(x,(p-1)//2,p)==1 else -1
    return q
def primroot(p):
    if p==2: return 1
    f=set(); n=p-1; d=2
    while d*d<=n:
        if n%d==0:
            f.add(d)
            while n%d==0: n//=d
        d+=1
    if n>1: f.add(n)
    for g in range(2,p):
        if all(pow(g,(p-1)//f_,p)!=1 for f_ in f): return g
    return None
best=(10**9,None)
def consider(a,tag,cyclic=True):
    global best
    a=np.asarray(a,dtype=np.int32); L=len(a)
    if L<N: return
    offs=range(L) if cyclic else range(L-N+1)
    for o in offs:
        w=np.take(a,np.arange(o,o+N),mode='wrap')
        e=Eof(w)
        if e<best[0]:
            best=(e,(tag,o)); print("E",e,tag,o,flush=True)
t0=time.time()
P=primes(1500)
for p in P:
    if p<3: continue
    L=legvals(p)
    for k in range(1,6):
        if k*p<N: continue
        if k*p>4*N: break
        consider(np.tile(L,k),('leg%d'%k,p))
# Galois: power-ordered legendre
for p in P:
    if p<3 or p>600: continue
    g=primroot(p)
    if g is None: continue
    seq=np.empty(p-1,dtype=np.int32); x=1
    for k in range(p-1):
        seq[k]= 1 if pow(x,(p-1)//2,p)==1 else -1
        x=(x*g)%p
    consider(seq,('gal',p,g))
    consider(np.concatenate([seq,seq]),('gald',p,g))
# Jacobi
for i,p in enumerate(P):
    if p>100: break
    for q in P[i+1:]:
        v=p*q
        if v>4*N: break
        if v<N: continue
        sp=np.array([0 if x%p==0 else (1 if pow(x%p,(p-1)//2,p)==1 else -1) for x in range(v)],dtype=np.int32)
        sq=np.array([0 if x%q==0 else (1 if pow(x%q,(q-1)//2,q)==1 else -1) for x in range(v)],dtype=np.int32)
        jac=np.where((sp==0)|(sq==0),1,sp*sq).astype(np.int32)
        consider(jac,('jac',p,q),cyclic=False); consider(jac,('jacc',p,q),cyclic=True)
print("BEST",best,"time",time.time()-t0)
