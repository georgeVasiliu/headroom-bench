N=178
def E(a):
    n=len(a); e=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k)); e+=c*c
    return e
def F(e,n=N): return n*n/(2*e)
# Rudin-Shapiro
rs=[]
e=0
n=0
while len(rs)<N:
    x=n; c=0
    while x:
        if x&3==3: c+=1
        x>>=1
    rs.append((-1)**c); n+=1
print("RS", E(rs), F(E(rs)))
# Legendre for primes near 178
def leg(p):
    qr=set((i*i)%p for i in range(1,p))
    return [1 if i in qr else -1 for i in range(p)]
def bestrot(p):
    L=leg(p)
    best=(10**18,None)
    for r in range(p):
        a=[L[(i+r)%p] for i in range(p)]
        a[0]=1
        a=a[:N]
        e=E(a)
        if e<best[0]: best=(e,r)
    return best
for p in [179,181,191,193]:
    print("Legendre rot p=%d"%p, bestrot(p))
# m-sequence length 127 & 255
def mseq(m,poly):
    n=(1<<m)-1
    st=1; out=[]
    for _ in range(n):
        out.append(1 if (st&1) else -1)
        b=st&1; st>>=1
        if b: st^=poly
    return out
for m,poly in [(7,0b1001),(7,0b10000011),(8,0b101110001),(8,0b100011101)]:
    s=mseq(m,poly)
    a=s[:N]
    print("mseq m=%d poly=%d len=%d"%(m,poly,len(s)), E(a), F(E(a)))
