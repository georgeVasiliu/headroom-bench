import sys, numpy as np
sys.path.insert(0,'acorr'); from ls import *
def primes(a,b): return [p for p in range(a,b) if all(p%q for q in range(2,int(p**.5)+1))]
res=[]
for p in primes(120,240):
    L=legendre(p); b=(1<<60,None)
    for rot in range(p):
        s=np.roll(L,-rot)
        x=s[:N] if p>=N else np.concatenate([s,s,s])[:N]
        for first in (1,-1):       # value at the 0 element
            y=x.copy()
            e=energy(y)
            if e<b[0]: b=(e,rot,y)
    res.append((b[0],p,b[1])); 
res.sort(); print(res[:12])
p=res[0][1]
