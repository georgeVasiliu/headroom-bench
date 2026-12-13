import numpy as np
N=650
# Liouville
spf=list(range(N+1))
for i in range(2,int(N**0.5)+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j: spf[j]=i
Om=[0]*(N+1)
for n in range(2,N+1):
    Om[n]=Om[n//spf[n]]+1
lam=[0]*(N+1)
for n in range(1,N+1): lam[n]=1 if Om[n]%2==0 else -1
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
print("E lam",energy(lam))
# also thue-morse
tm=[0]*(N+1)
for n in range(1,N+1): tm[n]=1 if bin(n).count('1')%2==0 else -1
print("E tm",energy(tm))
# rudin-shapiro
rs=[0]*(N+1)
def rsval(n):
    # Rudin-Shapiro: (-1)^(number of 11 in binary)
    return 1 if (bin(n).count('11'))%2==0 else -1
for n in range(1,N+1): rs[n]=rsval(n)
print("E rs",energy(rs))
# Mertens values
M=[0]*(N+1); s=0
for m in range(1,N+1):
    s+=lam[m]; M[m]=s
print("Mertens:", M[1:60])
print("sum M^2", sum(v*v for v in M))
