import sys, random
N=650
def energy(x):
    # x 1-indexed list length N+1
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]
            E+=t*t
    return E
def popcount(n): return bin(n).count('1')
cands={}
cands['alt']=[0]+[1 if i%2==1 else -1 for i in range(1,N+1)]
cands['alt2']=[0]+[-1 if i%2==1 else 1 for i in range(1,N+1)]
cands['tm']=[0]+[(-1)**popcount(i) for i in range(1,N+1)]
def sieve_lam(n):
    spf=list(range(n+1))
    i=2
    while i*i<=n:
        if spf[i]==i:
            for j in range(i*i,n+1,i):
                if spf[j]==j: spf[j]=i
        i+=1
    lam=[0]*(n+1); lam[1]=1
    for m in range(2,n+1):
        lam[m]=-lam[m//spf[m]]
    return lam
lam=sieve_lam(N)
cands['liouville']=[0]+lam[1:]
random.seed(1)
cands['rand']=[0]+[random.choice([1,-1]) for _ in range(N)]
# legendre symbol mod 653
p=653
def leg(a):
    r=pow(a,(p-1)//2,p)
    return 1 if r==1 else -1
cands['chi653']=[0]+[leg(i) for i in range(1,N+1)]
# paperfolding / rudin-shapiro
def rs(n):
    # rudin-shapiro +-1
    a,b=1,1
    for _ in range(n.bit_length()):
        pass
    # compute via recurrence: rs(2n)=rs(n)*... use known: r(n)=(-1)^{number of '11' in binary}
    return (-1)**(bin(n).count('11'))
cands['rs']=[0]+[rs(i) for i in range(1,N+1)]
for k,v in cands.items():
    print(k, energy(v), 10**9//energy(v))
