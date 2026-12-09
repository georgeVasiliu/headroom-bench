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
    x=np.asarray(x,dtype=int)
    print(name, E(x), 10**9//E(x))

# candidates
n=np.arange(1,N+1)
tm=np.array([(-1)**bin(i).count('1') for i in n])
show("thuemorse",tm)
# liouville
def liou(M):
    lam=np.ones(M+1,dtype=int)
    spf=np.zeros(M+1,dtype=int)
    for i in range(2,M+1):
        if spf[i]==0:
            for j in range(i,M+1,i):
                if spf[j]==0: spf[j]=i
    for i in range(2,M+1):
        p=spf[i]; m=i//p
        lam[i]= -lam[m] if m%p else 0
        if m%p==0: lam[i]=0
    # fix: completely multiplicative: lam[i]=lam[i//p]*lam[p]
    lam2=np.ones(M+1,dtype=int)
    for i in range(2,M+1):
        p=spf[i]; lam2[i]=-lam2[i//p]
    return lam2
lam=liou(N)
show("liouville",lam[1:])
# mobius-ish not +-1
# rudin-shapiro
rs=np.zeros(N,dtype=int)
a,b=1,1
for i in range(N):
    # rudin shapiro via 2-bit rule
    pass
def rudin(M):
    r=[1]
    while len(r)<M:
        cur=r
        r=cur+[1 if ((i>>0)&1)^0 else 0 for i in range(len(cur))]
    return r
# legendre
for p in [13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73]:
    x=np.array([1 if pow(i%p,(p-1)//2,p)==1 else (-1 if pow(i%p,(p-1)//2,p)==p-1 else 1) for i in n])
    show("legendre%d"%p,x)
show("alt",np.array([(-1)**(i) for i in n]))
show("alt2",np.array([1 if i%2 else -1 for i in n]))
np.random.seed(1)
show("random",np.random.choice([-1,1],N))
