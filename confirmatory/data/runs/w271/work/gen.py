N=178
def E(seq):
    n=len(seq); s=0
    for k in range(1,n):
        c=sum(seq[i]*seq[i+k] for i in range(n-k)); s+=c*c
    return s
p=179
sq={(i*i)%p for i in range(1,p)}
L=[1 if (i%p)==0 or (i%p) in sq else -1 for i in range(1,p+1)]
best=(10**18,None,None)
for r in range(p):
    rot=L[r:]+L[:r]
    for cut in range(p):
        s=rot[:cut]+rot[cut+1:]
        e=E(s)
        if e<best[0]: best=(e,r,cut,s)
print("best",best[0],best[1],best[2])
open('/work/leg.txt','w').write(''.join('+' if v>0 else '-' for v in best[3])+'\n')
