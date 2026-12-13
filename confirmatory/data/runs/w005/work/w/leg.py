import sys
def isprime(p):
    if p<2: return False
    i=2
    while i*i<=p:
        if p%i==0: return False
        i+=1
    return True
def E(seq):
    n=len(seq); e=0
    for k in range(1,n):
        c=0
        for i in range(n-k): c+=seq[i]*seq[i+k]
        e+=c*c
    return e
N=178
best=None
for p in range(179,400):
    if not isprime(p): continue
    # legendre symbols
    L=[1]*p
    for i in range(1,p):
        L[i]=1 if pow(i,(p-1)//2,p)==1 else -1
    for r in range(p):
        rot=[L[(r+j)%p] for j in range(p)]
        for cut in ('tail','head'):
            if cut=='tail': s=rot[:N]
            else: s=rot[p-N:]
            e=E(s)
            if best is None or e<best[0]:
                best=(e,p,r,cut,s)
    # also appended/other variants: use first N of rotation starting at 0 done
print(best[0],best[1],best[2],best[3],'MF=%.3f'%(N*N/(2*best[0])))
print(''.join('+' if x>0 else '-' for x in best[4]))
