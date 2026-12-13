p=179
qr=set((i*i)%p for i in range(1,p))
L=[1 if (i==0 or i in qr) else -1 for i in range(p)]
best=None
def energy(a):
    n=len(a);E=0
    for k in range(1,n):
        c=sum(a[i]*a[i+k] for i in range(n-k)); E+=c*c
    return E
for r in range(p):
    a=[L[(i+r)%p] for i in range(178)]
    E=energy(a)
    if best is None or E<best[0]: best=(E,r,a)
E,r,a=best
print("E",E,"r",r)
open('/work/leg_seed.txt','w').write(''.join('+' if v>0 else '-' for v in a)+'\n')
open('/work/solution.txt','w').write(''.join('+' if v>0 else '-' for v in a)+'\n')
