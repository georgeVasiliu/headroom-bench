def legendre_seq(p, rot=0, a0=1):
    qr=set((i*i)%p for i in range(1,p))
    L=[0]*p
    for i in range(p):
        L[i]=a0 if i==0 else (1 if i in qr else -1)
    return [L[(i+rot)%p] for i in range(p)]
def energy(a):
    n=len(a); E=0
    for k in range(1,n):
        s=sum(a[i]*a[i+k] for i in range(n-k)); E+=s*s
    return E
p=179
best=None
for a0 in (1,-1):
    for rot in range(p):
        a=legendre_seq(p,rot,a0)
        for s in range(p-178+1):
            w=a[s:s+178]; e=energy(w)
            if best is None or e<best[0]: best=(e,w)
print(best[0])
open("/work/c/leg178.txt","w").write(''.join('+' if v>0 else '-' for v in best[1])+"\n")
