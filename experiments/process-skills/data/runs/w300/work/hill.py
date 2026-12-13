import random
N=650
primes=[]
sieve=[True]*(N+1)
for i in range(2,N+1):
    if sieve[i]:
        primes.append(i)
        for j in range(i*i,N+1,i): sieve[j]=False
NP=len(primes)
# precompute for each prime the list of (i, pk) with pk | i
def build(c):
    x=[1]*(N+1)
    for p in primes:
        s=c[p]; pk=p
        while pk<=N:
            for i in range(pk,N+1,pk): x[i]*=s
            pk*=p
    return x
def energy(x):
    P=0; L=[0]*(N+1)
    for m in range(1,N+1):
        P+=x[m]; L[m]=L[m-1]+P*P
    return sum(L[N//d] for d in range(1,N+1))
def weight(x):  # returns E
    return energy(x)
best=(10**18,None)
random.seed(1)
t0=None
for restart in range(300):
    if restart==0:
        c={p:-1 for p in primes}
    else:
        c={p:random.choice([1,-1]) for p in primes}
    x=build(c); e=energy(x)
    improved=True
    while improved:
        improved=False
        order=primes[:]; random.shuffle(order)
        for p in order:
            c[p]=-c[p]
            x2=build(c); e2=energy(x2)
            if e2<e:
                e=e2; x=x2; improved=True
            else:
                c[p]=-c[p]
    if e<best[0]:
        best=(e,x[:])
        print("restart",restart,"E",e)
print("BEST",best[0])
seq=''.join('+' if v==1 else '-' for v in best[1][1:])
open('best_mul.txt','w').write(seq+'\n')
print(seq[:80])
