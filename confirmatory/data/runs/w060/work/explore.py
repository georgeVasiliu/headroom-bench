N=650
def E_of(x):
    # x list 1-indexed len N+1
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
# liouville
lam=[0]*(N+1)
spf=list(range(N+1))
for i in range(2,N+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j: spf[j]=i
def bigomega(n):
    c=0
    while n>1:
        n//=spf[n]; c+=1
    return c
lam=[0]+[1 if bigomega(n)%2==0 else -1 for n in range(1,N+1)]
print("liouville E",E_of(lam))
M=[0]*(N+1)
for m in range(1,N+1): M[m]=M[m-1]+lam[m]
print("max|M|",max(abs(v) for v in M[1:]))
print("E via formula",sum((N//m)*M[m]*M[m] for m in range(1,N+1)))
print("M:",M[1:40])
# thue morse
tm=[0]*(N+1)
for n in range(1,N+1): tm[n]=1 if bin(n).count('1')%2==0 else -1
print("thuemorse E",E_of(tm))
# alternating
alt=[0]+[1 if n%2==1 else -1 for n in range(1,N+1)]
print("alt E",E_of(alt))
import random
random.seed(1)
r=[0]+[random.choice([1,-1]) for _ in range(N)]
print("random E",E_of(r))
# legendre
def legendre_chi(p):
    chi=[0]*(N+1)
    for n in range(1,N+1):
        if n%p==0: chi[n]=1
        else: chi[n]=1 if pow(n%p,(p-1)//2,p)==1 else -1
    return chi
for p in [647,643,641,631]:
    c=legendre_chi(p)
    print("legendre",p,E_of(c))
