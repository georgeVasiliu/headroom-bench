import numpy as np, sys, time
N=650
A=np.load('A.npy')
diag=np.diag(A).copy()
def E(x): return int(x@A@x)
def Ebrute(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=int(x[i]); E+=t*t
    return E
def descend(x, Ax=None):
    if Ax is None: Ax=A@x
    d=-4*x*Ax+4*diag
    while True:
        a=int(np.argmin(d))
        if d[a]>=0: break
        v=int(x[a]); x[a]=-v; Ax=Ax-2*v*A[:,a]
        d=-4*x*Ax+4*diag
    return x,Ax
# test
spf=list(range(N+1))
for i in range(2,int(N**0.5)+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j: spf[j]=i
def liou(n):
    c=0
    while n>1:
        n//=spf[n]; c+=1
    return 1 if c%2==0 else -1
x=np.zeros(N+1,dtype=np.int64)
for i in range(1,N+1): x[i]=liou(i)
t0=time.time()
x,Ax=descend(x)
print("desc from liouville",E(x),Ebrute(x),time.time()-t0)
np.save('x_liou_desc.npy',x)
