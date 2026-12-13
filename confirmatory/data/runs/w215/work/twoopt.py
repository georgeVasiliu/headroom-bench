import numpy as np, time, sys
N=650
spf=np.zeros(N+1,dtype=np.int64)
for i in range(2,N+1):
    if spf[i]==0:
        for j in range(i,N+1,i):
            if spf[j]==0: spf[j]=i
primes=[i for i in range(2,N+1) if spf[i]==i]
P_=len(primes)
I=np.zeros((P_,N))
for j,p in enumerate(primes):
    for n in range(p,N+1,p):
        m=n;c=0
        while m%p==0: m//=p;c+=1
        if c%2==1: I[j,n-1]=1.0
w=(N//np.arange(1,N+1)).astype(np.float64)
oddidx=[np.nonzero(I[j])[0]+1 for j in range(P_)]
f=np.load('/work/best_mult5.npy')
F=f[1:].astype(np.float64)
A=np.cumsum(I*F,axis=1); P=np.cumsum(F)
E=float(w@(P*P)); print("E",E)
wP=w*P
bestd=(0,None)
t0=time.time()
for p in range(P_):
    Ap=A[p]
    for q in range(p+1,P_):
        Ic=np.cumsum(I[p]*I[q]*F)
        T=-2*Ap-2*A[q]+4*Ic
        d=float(w@(T*T))+2.0*float(wP@T)
        if d<bestd[0]-1e-9: bestd=(d,(p,q))
print("best 2-flip delta",bestd,"time",time.time()-t0)
