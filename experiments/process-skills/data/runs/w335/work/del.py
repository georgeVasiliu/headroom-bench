import numpy as np
def E(a):
    n=len(a); c=np.correlate(a,a,'full')[n-1:]
    return int((c[1:].astype(np.int64)**2).sum())
s=open('/work/sk2.txt').read().strip()
a=np.array([1 if ch=='+' else -1 for ch in s],dtype=np.int64)
print("len",len(a),"E179",E(a))
best=(10**9,None)
for d in range(len(a)):
    b=np.concatenate([a[:d],a[d+1:]])
    e=E(b)
    if e<best[0]: best=(e,b.copy(),d)
print("best deletion E=",best[0],"at",best[2],"score",15842000000//best[0])
seq=''.join('+' if x>0 else '-' for x in best[1])
open('/work/del2.txt','w').write(seq+'\n')
print(len(seq))
