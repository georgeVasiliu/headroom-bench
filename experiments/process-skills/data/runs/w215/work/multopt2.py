import numpy as np, time, sys
N=650
spf=np.zeros(N+1,dtype=np.int64)
for i in range(2,N+1):
    if spf[i]==0:
        for j in range(i,N+1,i):
            if spf[j]==0: spf[j]=i
primes=[i for i in range(2,N+1) if spf[i]==i]
oddmult={}
for p in primes:
    lst=[]
    for n in range(p,N+1,p):
        m=n;c=0
        while m%p==0: m//=p;c+=1
        if c%2==1: lst.append(n)
    oddmult[p]=lst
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
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
tlim=float(sys.argv[2]) if len(sys.argv)>2 else 30.0
t0=time.time(); best=None; nres=0
while time.time()-t0<tlim:
    nres+=1
    sgn={p:int(rng.choice([-1,1])) for p in primes}
    f=build(sgn); e=Eof(f)
    improved=True
    while improved:
        improved=False
        order=list(primes); rng.shuffle(order)
        for p in order:
            for n in oddmult[p]: f[n]=-f[n]
            e2=Eof(f)
            if e2<e: e=e2; improved=True
            else:
                for n in oddmult[p]: f[n]=-f[n]
    if best is None or e<best[0]:
        best=(e,f.copy()); print(nres,e,round(time.time()-t0,2),flush=True)
        np.save('best_mult2.npy',f)
print("BEST",best[0],"restarts",nres)
