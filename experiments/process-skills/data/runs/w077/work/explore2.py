import random
N=650
def Eparts(x):
    parts=[]
    for d in range(1,N+1):
        t=0; e=0
        for i in range(d,N+1,d):
            t+=x[i-1]; e+=t*t
        parts.append(e)
    return parts
def thuemorse(n):
    return [1 if bin(i).count('1')%2==0 else -1 for i in range(n)]
x=thuemorse(N)
p=Eparts(x)
print("TM total",sum(p))
print("TM parts d=1..20",p[:20])
print("sum of parts d>325",sum(p[325:]))
# multiplicative greedy
primes=[]
sieve=[True]*(N+1)
for i in range(2,N+1):
    if sieve[i]:
        primes.append(i)
        for j in range(i*i,N+1,i): sieve[j]=False
def build(signs):
    f=[1]*(N+1)
    # f[n] = product over primes with exponent
    # do simple: for each n, factor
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
    return sum(Eparts(f))
signs={p:1 for p in primes}
best=Efull(build(signs))
print("all +:",best)
# greedy
for p in primes:
    b=None
    for s in (1,-1):
        signs[p]=s
        e=Efull(build(signs))
        if b is None or e<b[0]: b=(e,s)
    signs[p]=b[1]
e=Efull(build(signs))
print("greedy mult:",e)
# local search over prime signs
improved=True
while improved:
    improved=False
    for p in primes:
        signs[p]=-signs[p]
        e2=Efull(build(signs))
        if e2<e: e=e2; improved=True
        else: signs[p]=-signs[p]
print("local mult:",e)
f=build(signs)
print("".join('+' if v>0 else '-' for v in f))
