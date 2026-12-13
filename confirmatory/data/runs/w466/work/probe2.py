import random
N=650
w=[0]*(N+1)
for m in range(1,N+1): w[m]=N//m
# primes <= N
isp=[True]*(N+1); isp[0]=isp[1]=False
primes=[]
for p in range(2,N+1):
    if isp[p]:
        primes.append(p)
        for q in range(p*p,N+1,p): isp[q]=False
print("num primes", len(primes))
spf=list(range(N+1))
for p in primes:
    for q in range(p,N+1,p):
        if spf[q]==q: spf[q]=p
def build(sign):
    x=[0]*(N+1)
    x[1]=1
    for i in range(2,N+1):
        p=spf[i]; j=i//p
        # x[i]=x[j]*sign[p]
        x[i]=x[j]*sign[p]
    return x
def Egen(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
def Emult(x):
    E=0;t=0
    for m in range(1,N+1):
        t+=x[m]; E+=w[m]*t*t
    return E
sign={p:-1 for p in primes}
x=build(sign)
print("liouville E", Egen(x), "multE", Emult(x))
# check equal
# local search on prime signs
best=Egen(x); bestsign=dict(sign)
improved=True
sweep=0
while improved:
    improved=False; sweep+=1
    for p in primes:
        sign[p]=-sign[p]
        x=build(sign)
        e=Egen(x)
        if e<best:
            best=e; bestsign=dict(sign); improved=True
        else:
            sign[p]=-sign[p]
print("after greedy prime search sweeps",sweep,"E",best, "score",10**9//best)
open("mult_best.txt","w").write(''.join('+' if build(bestsign)[i]>0 else '-' for i in range(1,N+1)))
# print prefix sums stats
xb=build(bestsign)
P=[];t=0
for m in range(1,N+1):
    t+=xb[m]; P.append(t)
print("max |P|", max(abs(v) for v in P), "sumsq", sum(v*v for v in P))
