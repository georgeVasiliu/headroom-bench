import numpy as np, itertools

def legendre(p):
    # returns array of length p: L[i] = (i|p) for i=1..p-1, L[0]=+1
    s = np.ones(p, dtype=np.int64)
    for i in range(1,p):
        s[i] = 1 if pow(i,(p-1)//2,p)==1 else -1
    s[0] = 1
    return s

def E_of(a):
    a = np.asarray(a, dtype=np.float64)
    c = np.correlate(a,a,'full')[len(a):]  # lags 1..n-1
    return int(np.rint((c**2).sum()))

N=178
primes=[p for p in range(179,300) if all(p%d for d in range(2,int(p**.5)+1))]
best=None
res=[]
for p in primes:
    base=legendre(p)
    for sign0 in (1,-1):
        b=base.copy(); b[0]=sign0
        for r in range(p):
            rot=np.roll(b,-r)
            # take first 178
            a=rot[:N]
            e=E_of(a)
            res.append((e,p,sign0,r,'trunc'))
            # remove 3 consecutive from middle-ish? try deleting one element for p=179
            if p==N+1:
                for d in range(p):
                    a2=np.delete(rot,d)
                    e2=E_of(a2)
                    res.append((e2,p,sign0,r,'del%d'%d))
res.sort()
for x in res[:15]: print(x)
best=res[0]
# save best
p,sign0,r,mode=best[1],best[2],best[3],best[4]
base=legendre(p); base[0]=sign0
rot=np.roll(base,-r)
if mode=='trunc': a=rot[:N]
else: a=np.delete(rot,int(mode[3:]))
print('bestE',best[0],'p',p,'sign0',sign0,'rot',r,mode)
open('seed_leg.txt','w').write(''.join('+' if v>0 else '-' for v in a)+'\n')
