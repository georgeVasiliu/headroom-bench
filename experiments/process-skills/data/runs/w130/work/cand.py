import numpy as np
N=650
W=np.load('W.npy')[1:,1:]
Wd=np.diag(W).copy()
def E(x): return int(x@W@x)
# Liouville
spf=list(range(N+1))
for i in range(2,N+1):
    if spf[i]==i:
        for j in range(i,N+1,i):
            if spf[j]==j: spf[j]=i
def Omega(n):
    c=0
    while n>1:
        n//=spf[n]; c+=1
    return c
x=np.array([1]+[(-1)**Omega(i) for i in range(1,N+1)],dtype=np.int64)[1:]
print("Liouville",E(x))
print("Liouville alt",E(x*np.array([(-1)**i for i in range(1,N+1)])))
# Mobius-like: mu
def mob(n):
    c=0; 
    while n>1:
        p=spf[n]; n//=p
        if n%p==0: return 0
        c+=1
    return (-1)**c
y=np.array([mob(i) if mob(i)!=0 else 1 for i in range(1,N+1)],dtype=np.int64)
print("mu-ish",E(y))
# Thue-Morse
z=np.array([1]+[0]*N,dtype=np.int64)
for i in range(1,N+1): z[i]=1 if bin(i).count('1')%2==0 else -1
print("thue-morse",E(z[1:]))
# delta stats from best
xb=np.load('best1.npy')
g=W@xb
d=-4*xb*(g-Wd*xb)
print("delta stats",np.percentile(d,[1,10,50,90,99]),d.min(),d.max())
print("g stats",np.percentile(g,[1,50,99]),"Wd",np.percentile(Wd,[1,50,99]))
