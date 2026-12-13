import random, math, sys
N=650
L=[0]*(N+1)
for d in range(1,N+1): L[d]=N//d
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for k in range(1,L[d]+1):
            t+=x[k*d]; E+=t*t
    return E
LB=sum((L[d]+1)//2 for d in range(1,N+1))
print("LB0",LB, "pairs",sum(L[d] for d in range(1,N+1)))
def seq_from(f):
    return [0]+[f(i) for i in range(1,N+1)]
# alternating
print("alt",energy(seq_from(lambda i: 1 if i%2 else -1)))
# thue-morse
def tm(i): return 1 if bin(i).count('1')%2==0 else -1
print("thue-morse",energy(seq_from(tm)))
# liouville
def spf_sieve(n):
    spf=list(range(n+1))
    for i in range(2,int(n**0.5)+1):
        if spf[i]==i:
            for j in range(i*i,n+1,i):
                if spf[j]==j: spf[j]=i
    return spf
spf=spf_sieve(N)
def liou(i):
    if i==1: return 1
    c=0
    while i>1:
        p=spf[i]
        while i%p==0: i//=p; c+=1
    return -1 if c%2 else 1
print("liouville",energy(seq_from(liou)))
# random
random.seed(1)
print("random",energy(seq_from(lambda i: random.choice([1,-1]))))
# paperfolding
def pf(i):
    # regular paperfolding: 1,-1,-1,1 ... use n-th term of paperfolding
    # paperfolding: t(n)=(-1)^{?}
    return 1
# period patterns
for q in [4,6,8]:
    for bits in range(1,1<<q):
        pat=[1 if (bits>>k)&1 else -1 for k in range(q)]
        if sum(pat)!=0: continue
        e=energy(seq_from(lambda i: pat[(i-1)%q]))
        print("period",q,pat,e)
