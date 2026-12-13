N=178
def E(a):
    n=len(a); e=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k)); e+=c*c
    return e
p=179
qr=set((i*i)%p for i in range(1,p))
L=[1 if i in qr else -1 for i in range(p)]
best=(10**18,None)
for r in range(p):
    a=[L[(i+r)%p] for i in range(p)]; a[0]=1; a=a[:N]
    e=E(a)
    if e<best[0]: best=(e,a,r)
print("legendre best",best[0],best[2])
a=best[1]
open("leg.txt","w").write(''.join('+' if x>0 else '-' for x in a)+'\n')
# near skew analysis: compare a[N-1-i] with (-1)^i a[i]
for name,seq in [("leg",a)]:
    agree=sum(1 for i in range(N//2) if seq[N-1-i]==((-1)**i)*seq[i])
    print(name,"quasi-skew agreement",agree,"of",N//2, "E",E(seq))
for f in ["maA.txt","tb1.txt","tbB.txt","sa3.txt"]:
    try:
        s=open(f).read().strip()
    except: continue
    a=[1 if c=='+' else -1 for c in s]
    if len(a)!=N: print(f,"len",len(a)); continue
    agree=sum(1 for i in range(N//2) if a[N-1-i]==((-1)**i)*a[i])
    print(f,"E",E(a),"quasi-skew agree",agree,"of",N//2)
