import numpy as np
N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            tot+=t*t
    return tot
def show(name,x):
    x=np.asarray(x,dtype=int); e=E(x)
    print("%-14s E=%d score=%d"%(name,e,10**9//e))
n=np.arange(1,N+1)
spf=np.zeros(N+1,dtype=int)
for i in range(2,N+1):
    if spf[i]==0:
        for j in range(i,N+1,i):
            if spf[j]==0: spf[j]=i
lam=np.ones(N+1,dtype=int)
for i in range(2,N+1): lam[i]=-lam[i//spf[i]]
L=np.cumsum(lam[1:])
print("L(m) up to 60:",L[:60])
print("max|L|",np.abs(L).max(),"E_formula",int((L**2*np.array([650//m for m in n])).sum()))
show("liouville",lam[1:])
for p in [7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]:
    x=np.array([1 if (i%p!=0 and pow(int(i%p),(p-1)//2,p)==1) else (-1 if i%p!=0 else 1) for i in n])
    show("legendre%d"%p,x)
show("thue",np.array([(-1)**bin(i).count('1') for i in n]))
np.random.seed(1)
show("random",np.random.choice([-1,1],N))
