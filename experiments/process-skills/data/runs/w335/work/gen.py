import numpy as np
def Emany(a):
    n=len(a); c=np.correlate(a,a,'full')[n-1:]
    return int((c[1:].astype(np.int64)**2).sum())
def chi(p):
    s=np.full(p,-1,dtype=np.int64)
    for i in range(1,p): s[(i*i)%p]=1
    return s
best=(10**9,None)
for p in (173,179,181,191,193):
    s=chi(p)
    for zero in (1,-1):
        base=s.copy(); base[0]=zero
        for r in range(p):
            rot=np.concatenate([base[r:],base[:r]])
            for d in range(p):
                a=np.concatenate([rot[:d],rot[d+1:]])
                if len(a)!=178: continue
                e=Emany(a)
                if e<best[0]: best=(e,a.copy())
print("best",best[0])
seq=''.join('+' if x>0 else '-' for x in best[1])
open('/work/leg.txt','w').write(seq+'\n')
print(len(seq))
