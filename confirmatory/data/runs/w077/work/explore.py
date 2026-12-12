import random
N=650
def E(x):
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; e+=t*t
    return e
def liouville(n):
    # completely multiplicative with lambda(p)=-1
    spf=list(range(n+1))
    i=2
    while i*i<=n:
        if spf[i]==i:
            for j in range(i*i,n+1,i):
                if spf[j]==j: spf[j]=i
        i+=1
    lam=[1]*(n+1)
    for m in range(2,n+1):
        p=spf[m]; lam[m]=-lam[m//p]
    return lam[1:]
def thuemorse(n):
    return [1 if bin(i).count('1')%2==0 else -1 for i in range(n)]
def rudinshapiro(n):
    # RS: a(n)=(-1)^{number of '11' in binary of n}
    out=[]
    for i in range(n):
        s=bin(i)[2:]
        c=sum(1 for j in range(len(s)-1) if s[j]=='1' and s[j+1]=='1')
        out.append(-1 if c%2 else 1)
    return out
def perioddouble(n):
    out=[]
    for i in range(1,n+1):
        v=0; m=i
        while m%2==0: v+=1; m//=2
        out.append(-1 if v%2 else 1)
    return out
def legendre(n,mod):
    return [1 if pow(i,(mod-1)//2,mod)==1 else -1 for i in range(1,n+1)]
cands={}
cands['alt']=[1 if i%2==0 else -1 for i in range(1,N+1)]
cands['liouville']=liouville(N)
cands['thuemorse']=thuemorse(N)
cands['rudinshapiro']=rudinshapiro(N)
cands['perdouble']=perioddouble(N)
random.seed(1)
for k in range(3):
    cands['rand%d'%k]=[random.choice([1,-1]) for _ in range(N)]
for m in [5,7,11,13,17,19,23,29,31]:
    cands['legendre%d'%m]=legendre(N,m)
for k,v in cands.items():
    print(k,E(v))
