N=650
primes=[]
sieve=[True]*(N+1)
for i in range(2,N+1):
    if sieve[i]:
        primes.append(i)
        for j in range(i*i,N+1,i): sieve[j]=False
def build(signs):
    f=[1]*(N+1)
    for n in range(2,N+1):
        m=n; v=1
        for pr in primes:
            if pr*pr>m: break
            if m%pr==0:
                while m%pr==0:
                    m//=pr; v*=signs[pr]
        if m>1: v*=signs[m]
        f[n]=v
    return f[1:]
def Efull(f):
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=f[i-1]; e+=t*t
    return e
signs={p:1 for p in primes}
for p in primes:
    b=None
    for s in (1,-1):
        signs[p]=s
        e=Efull(build(signs))
        if b is None or e<b[0]: b=(e,s)
    signs[p]=b[1]
e=Efull(build(signs))
improved=True
while improved:
    improved=False
    for p in primes:
        signs[p]=-signs[p]
        e2=Efull(build(signs))
        if e2<e: e=e2; improved=True
        else: signs[p]=-signs[p]
f=build(signs)
print("E=",e)
open('sol_mult.txt','w').write("".join('+' if v>0 else '-' for v in f)+"\n")
# lower bound: odd m
lb=sum(N//m for m in range(1,N+1) if m%2==1)
print("odd-m lower bound:",lb)
# breakdown by m group
import collections
w=[N//m for m in range(1,N+1)]
F=[0]*(N+1)
for m in range(1,N+1): F[m]=F[m-1]+f[m-1]
print("check E via weights:",sum(w[m-1]*F[m]*F[m] for m in range(1,N+1)))
print("m=1..10 contrib:",[ (m,w[m-1]*F[m]*F[m]) for m in range(1,11)])
print("F:",F[1:41])
