import math, random
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            E+=t*t
    return E
def alt(): return [1 if i%2 else -1 for i in range(N)]
def p4(): return [1 if (i%4) in (1,2) else -1 for i in range(N)]
def thue(): return [1 if bin(i).count('1')%2==0 else -1 for i in range(N)]
def rudin():
    # Rudin-Shapiro: a(n)=(-1)^{number of '11' in binary}
    r=[]
    for i in range(N):
        b=bin(i)[2:]
        r.append(1 if b.count('11')%2==0 else -1)
    return r
def liouville():
    n=N+1
    spf=list(range(n))
    lam=[1]*n
    om=[0]*n
    for p in range(2,n):
        if spf[p]==p:
            for m in range(p,n,p):
                if spf[m]==m: spf[m]=p
    for m in range(2,n):
        c=0;k=m
        while k%spf[m]==0:
            k//=spf[m];c+=1
        lam[m]=lam[k]*(-1)**c
    return lam[1:]
def beatty(al):
    return [1 if int(math.floor(i*al))%2==0 else -1 for i in range(1,N+1)]
def sturm(al):
    return [1 if (math.floor((i+1)*al)-math.floor(i*al)) else -1 for i in range(1,N+1)]
def legendre(p):
    out=[]
    for i in range(1,N+1):
        v=pow(i%p,(p-1)//2,p)
        out.append(1 if v==1 else -1)
    return out
def mobius_like(): pass
random.seed(1)
print("alt",energy(alt()))
print("p4",energy(p4()))
print("thue",energy(thue()))
print("rudin",energy(rudin()))
print("liou",energy(liouville()))
for al in [math.sqrt(2), (1+5**0.5)/2, math.pi, math.e, math.sqrt(3)]:
    print("beatty",round(al,3),energy(beatty(al)))
for al in [0.3,0.4,0.5,0.6,0.7,math.sqrt(2)-1,(3-5**0.5)/2]:
    print("sturm",round(al,3),energy(sturm(al)))
for p in [3,5,7,11,13,17,19,23,29,31,37,41,43,47]:
    print("legendre",p,energy(legendre(p)))
tot=0
for t in range(20):
    xs=[random.choice([1,-1]) for _ in range(N)]
    tot+=energy(xs)
print("rand",tot/20)
