def energy(a):
    n=len(a); E=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k))
        E+=c*c
    return E
N=178
def legendre(p):
    qr=set((i*i)%p for i in range(1,p))
    return [1]+[1 if i in qr else -1 for i in range(1,p)]
best=(10**9,None)
p=179
L=legendre(p)
for r in range(p):
    for sg in [1,-1]:
        a=[sg*L[(r+i)%p] for i in range(N)]
        e=energy(a)
        if e<best[0]: best=(e,a)
print("best legendre181trunc",best[0])
# also try p=181 legendre (181 prime) truncated
for p2 in [181,183,185,187,191,193]:
    # only primes
    ok=all(p2%d for d in range(2,int(p2**.5)+1))
    if not ok: continue
    L2=legendre(p2)
    b2=(10**9,None)
    for r in range(p2):
        for sg in [1,-1]:
            a=[sg*L2[(r+i)%p2] for i in range(N)]
            e=energy(a)
            if e<b2[0]: b2=(e,a)
    print("p",p2,b2[0])
    if b2[0]<best[0]: best=b2
open("/work/seed_leg.txt","w").write(''.join('+' if x>0 else '-' for x in best[1])+'\n')
print("saved",best[0])
