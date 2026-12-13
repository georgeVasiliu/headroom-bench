import sys,random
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
    e=E(x); print(name,e,10**9//e)
# alternating
show("alt",[1 if i%2==0 else -1 for i in range(N)])
# liouville
def sieve(n):
    spf=list(range(n+1))
    for i in range(2,int(n**.5)+1):
        if spf[i]==i:
            for j in range(i*i,n+1,i):
                if spf[j]==j: spf[j]=i
    return spf
spf=sieve(N)
def liou(n):
    r=1
    while n>1:
        p=spf[n]; c=0
        while n%p==0: n//=p; c+=1
        if c%2: r=-r
    return r
show("liouville",[liou(i) for i in range(1,N+1)])
show("thuemorse",[(-1)**bin(i).count('1') for i in range(1,N+1)])
random.seed(1)
best=None
for _ in range(3):
    x=[random.choice([1,-1]) for _ in range(N)]
    show("rand",x)
