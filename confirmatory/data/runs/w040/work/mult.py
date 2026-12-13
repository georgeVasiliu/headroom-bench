import random, sys
N=650
spf=list(range(N+1))
for i in range(2,int(N**0.5)+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j: spf[j]=i
primes=[n for n in range(2,N+1) if spf[n]==n]
W=[0]+[N//m for m in range(1,N+1)]
def obj(sg):
    x=[1]*(N+1)
    T=0; tot=0
    for n in range(2,N+1):
        x[n]=sg[spf[n]]*x[n//spf[n]]
    for m in range(1,N+1):
        T+=x[m]
        tot+=T*T*W[m]
    return tot,x
def Efull(x):
    tot=0
    for d in range(1,N+1):
        s=0
        for i in range(d,N+1,d):
            s+=x[i-1]
            tot+=s*s
    return tot
best=None
random.seed(1)
for restart in range(40):
    sg={p:random.choice([1,-1]) for p in primes}
    cur,_=obj(sg)
    improved=True
    while improved:
        improved=False
        order=primes[:]; random.shuffle(order)
        for p in order:
            sg[p]*=-1
            v,_=obj(sg)
            if v<cur: cur=v; improved=True
            else: sg[p]*=-1
    if best is None or cur<best[0]:
        best=(cur,dict(sg))
        print("best",cur,flush=True)
sg=best[1]
v,x=obj(sg)
print("final",v,"Efull",Efull(x[1:]))
print(''.join('+' if c>0 else '-' for c in x[1:]))
open('mult_best.txt','w').write(''.join('+' if c>0 else '-' for c in x[1:]))
