N=178
def E(seq):
    n=len(seq); s=0
    for k in range(1,n):
        c=sum(seq[i]*seq[i+k] for i in range(n-k)); s+=c*c
    return s
def leg(p):
    # legendre symbol sequence length p: a_i = (i|p), i=1..p  (a_p = (0|p)=1)
    sq={ (i*i)%p for i in range(1,p) }
    return [1 if (i%p)==0 or (i%p) in sq else -1 for i in range(1,p+1)]
best=(10**18,None)
for p in (179,):
    L=leg(p)
    for r in range(p):
        rot=L[r:]+L[:r]
        for cut in range(p):
            s=rot[:cut]+rot[cut+1:]
            e=E(s)
            if e<best[0]: best=(e,(p,r,cut))
print("leg179 delete-one best",best)
# jacobi length 178 = 2*89
def jac(n,primes):
    def jac1(a,p):
        if a%p==0: return 0
        sq={(i*i)%p for i in range(1,p)}
        return 1 if a%p in sq else -1
    out=[]
    for i in range(1,n+1):
        v=1
        for p in primes: v*=jac1(i,p)
        out.append(v)
    return out
J=jac(178,[2,89])
print("jacobi178 direct E",E(J))
best2=(E(J),None)
for r in range(178):
    rot=J[r:]+J[:r]
    e=E(rot)
    if e<best2[0]: best2=(e,r)
print("jacobi178 best rotation",best2)
