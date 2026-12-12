import numpy as np, time
N=178
def legvals(p):
    q=np.zeros(p,dtype=np.int8); q[0]=1
    for x in range(1,p): q[x]= 1 if pow(x,(p-1)//2,p)==1 else -1
    return q
def Evec(W):
    M=W.shape[0]; E=np.zeros(M,dtype=np.int64)
    for k in range(1,N):
        c=(W[:,:N-k].astype(np.int32)*W[:,k:].astype(np.int32)).sum(axis=1)
        E+=c.astype(np.int64)**2
    return E
best=[10**9,None]
def scan2copy(p,deadline):
    L=legvals(p)
    A=np.stack([np.roll(L,-r) for r in range(p)])   # p x p
    n2=N-p
    if n2<0 or n2>p: return
    V=A[:,:n2]
    W=np.concatenate([np.repeat(A,p,axis=0), np.tile(V,(p,1))],axis=1)  # (p*p, N)
    E=Evec(W)
    i=int(np.argmin(E))
    e=int(E[i]); r1=i//p; r2=i%p
    if e<best[0]:
        best[0]=e; best[1]=(p,r1,r2)
        print("E",e,"p",p,"r1",r1,"r2",r2,flush=True)
        seq=W[i]
        open('seed2.txt','w').write(''.join('+' if v>0 else '-' for v in seq)+'\n')
t0=time.time()
for p in [163,157,167,151,149,173,139,131,127,113,109,107,103,101,97,89]:
    if time.time()-t0>14: break
    if p>N or N-p>p: continue
    scan2copy(p,0)
print("BEST",best[0],best[1],"time",time.time()-t0)
