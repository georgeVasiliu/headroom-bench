import numpy as np, itertools, math
N=650
A=np.load('A.npy')
def E(x): 
    x=np.asarray(x,dtype=np.int64); return int(x@A@x)
def digitsum(n,b):
    s=0
    while n: s+=n%b; n//=b
    return s
cands={}
for b in range(2,13):
    cands['tm%d'%b]=[(-1)**digitsum(i,b) for i in range(N)]
for b in range(2,13):
    cands['tm%dm'%b]=[1 if digitsum(i,b)%b==0 else -1 for i in range(N)]
# sturmian
best=[]
for q in range(2,61):
    for p in range(1,q):
        if math.gcd(p,q)!=1: continue
        x=[(-1)**((i*p)//q) for i in range(N)]
        best.append((E(x),'sturm %d/%d'%(p,q),x))
# also beatty with floor + offset
for q in range(2,41):
    for p in range(1,q):
        if math.gcd(p,q)!=1: continue
        x=[(-1)**(2*((i*p)%q)//q) for i in range(N)]
        best.append((E(x),'sturm2 %d/%d'%(p,q),x))
res=[]
for k,v in cands.items(): res.append((E(v),k,v))
res.sort(key=lambda t:t[0])
for e,k,v in res[:12]: print(e,k)
best.sort(key=lambda t:t[0])
print('---sturmian top')
for e,k,v in best[:12]: print(e,k)
np.save('best_sturm.npy',np.array(best[0][2]))
