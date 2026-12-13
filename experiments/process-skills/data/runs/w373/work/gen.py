import numpy as np, sys
N=650
def buildQ():
    Q=np.zeros((N+1,N+1),dtype=np.float64)
    for d in range(1,N+1):
        Md=N//d
        idx=np.arange(d,N+1,d)
        for m in range(1,Md+1):
            sub=idx[:m]
            Q[np.ix_(sub,sub)]+=1.0
    return Q
def Efull(x):
    x=[0]+list(x); e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; e+=t*t
    return e
Q=buildQ()
w,V=np.linalg.eigh(Q[1:,1:])
print('min eig',w[0], 'bound', w[0]*N, flush=True)
Qi=np.rint(Q[1:,1:]).astype(np.int64)
def Efast(x):
    return int(x@Qi@x)
# check consistency
xx=np.array([1]+[-1]*650)
print('check',Efull(xx[1:]),Efast(xx[1:]))
K=40
cands=[]
best=None
for trial in range(8000):
    g=np.random.randn(K)
    v=V[:,:K]@g
    x=np.sign(v); x[x==0]=1
    e=Efast(x.astype(np.int64))
    if best is None or e<best[0]:
        best=(e,x.copy()); print('trial',trial,'E',e,flush=True)
    cands.append((e,x.copy()))
cands.sort(key=lambda t:t[0])
np.save('cands.npy',np.array([c[1] for c in cands[:200]]))
np.save('candE.npy',np.array([c[0] for c in cands[:200]]))
for i in range(5):
    x=cands[i][1]
    open('start%d.txt'%i,'w').write(''.join('+' if s>0 else '-' for s in x)+'\n')
print('top',[c[0] for c in cands[:10]])
