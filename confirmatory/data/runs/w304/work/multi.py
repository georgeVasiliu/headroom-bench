import numpy as np, time
N=650
A=np.load('A.npy'); diag=np.diag(A).copy()
def E(x): return int(x@A@x)
def descend(x):
    Ax=A@x
    d=-4*x*Ax+4*diag
    while True:
        a=int(np.argmin(d))
        if d[a]>=0: break
        v=int(x[a]); x[a]=-v; Ax=Ax-2*v*A[:,a]
        d=-4*x*Ax+4*diag
    return x,E(x)
rng=np.random.default_rng(0)
res=[]
best=None;bx=None
t0=time.time()
for t in range(300):
    x=np.zeros(N+1,dtype=np.int64); x[1:]=rng.choice([-1,1],N)
    x,e=descend(x)
    res.append(e)
    if best is None or e<best: best=e;bx=x.copy()
print("random multistart best",best,"mean",np.mean(res),"min",min(res),"time",time.time()-t0)
np.save('x_rand.npy',bx)
# structure of liouville descent
xl=np.load('x_liou_desc.npy')
print("liou desc E",E(xl))
# check multiplicative
bad=0
for a in range(1,60):
    for b in range(1,60):
        if a*b<=650:
            if xl[a]*xl[b]!=xl[a*b]: bad+=1
print("non-multiplicative pairs among small:",bad)
print(''.join('+' if v>0 else '-' for v in xl[1:]))
