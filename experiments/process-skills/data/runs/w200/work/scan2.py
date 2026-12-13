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
P=primes(1200)
for p in P:
    if p<3: continue
    L=legendre(p)
    reps=(N+p-1)//p
    if reps<1: reps=1
    for k in (reps,reps+1):
        if k*p<N: continue
        if k*p>3*N: continue
        consider(np.tile(L,k),('leg%d'%k,p))
    # alternating sign repeat
    if reps>=2:
        consider(np.concatenate([L,-L]),('legalt',p))
        consider(np.concatenate([L,L[::-1]]),('legrev',p))
# Jacobi pairs
for i,p in enumerate(P):
    if p>120: break
    for q in P[i+1:]:
        v=p*q
        if v>3*N: break
        if v<N: continue
        sp=np.array([0 if x%p==0 else (1 if pow(x%p,(p-1)//2,p)==1 else -1) for x in range(v)],dtype=np.int32)
        sq=np.array([0 if x%q==0 else (1 if pow(x%q,(q-1)//2,q)==1 else -1) for x in range(v)],dtype=np.int32)
        jac=np.where((sp==0)|(sq==0),1,sp*sq).astype(np.int32)
        consider(jac,('jac',p,q),cyclic=False)
        consider(jac,('jacc',p,q),cyclic=True)
# m-sequences
def mseq(n,taps):
    st=[1]*n; out=[]
    for _ in range((1<<n)-1):
        out.append(st[-1]); fb=0
        for t in taps: fb^=st[t]
        st=[fb]+st[:-1]
    return np.array([1 if b==0 else -1 for b in out],dtype=np.int32)
for taps in [(0,3),(0,4),(0,5),(0,7),(0,1,2,7),(0,2,3,4)]:
    m=mseq(8,taps)
    consider(m,('m8',taps)); consider(np.concatenate([m,m]),('m8d',taps))
    m7=mseq(7,(0,1)); consider(np.concatenate([m7,m7]),('m7d',0))
print("BEST",best,"time",time.time()-t0)
