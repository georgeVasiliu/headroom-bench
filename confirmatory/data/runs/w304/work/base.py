import numpy as np
N=650
K=[0]*(N+1)
for d in range(1,N+1): K[d]=N//d
A=np.zeros((N+1,N+1),dtype=np.int64)
for d in range(1,N+1):
    k=K[d]
    idx=np.arange(1,k+1)*d
    # w[i,j] = k - max(i,j) + 1
    I=np.arange(1,k+1)
    W=k-np.maximum(I[:,None],I[None,:])+1
    A[np.ix_(idx,idx)]+=W
np.save('A.npy',A)
print("diag sum",np.trace(A), "total",A.sum())
print("LB", sum((K[d]+1)//2 for d in range(1,N+1)))
def E(x):
    return int(x@A@x)
def Ebrute(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
# alternating
x=np.ones(N+1,dtype=np.int64); x[1:]=[1 if i%2 else -1 for i in range(1,N+1)]
print("alt",E(x),Ebrute(x))
# thue morse
def tm(i): return 1 if bin(i).count('1')%2==0 else -1
x=np.ones(N+1,dtype=np.int64)
for i in range(1,N+1): x[i]=tm(i)
print("TM",E(x),Ebrute(x))
# liouville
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
x=np.ones(N+1,dtype=np.int64)
for i in range(1,N+1): x[i]=liou(i)
print("Liouville",E(x),Ebrute(x))
# mobius
def mu(n):
    if n==1: return 1
    c=0
    while n>1:
        p=spf[n]; n//=p
        if n%p==0: return 0
        c+=1
    return -1 if c%2 else 1
x=np.ones(N+1,dtype=np.int64)
for i in range(1,N+1):
    m=mu(i); x[i]=m if m!=0 else 1
print("mu",E(x),Ebrute(x))
