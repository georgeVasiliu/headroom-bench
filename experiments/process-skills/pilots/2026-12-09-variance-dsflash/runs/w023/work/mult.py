import sys
N=650
# smallest prime factor sieve
spf=list(range(N+1))
for i in range(2,int(N**0.5)+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j: spf[j]=i
primes=[p for p in range(2,N+1) if spf[p]==p]
def build(signs):
    # signs: dict prime->+-1 ; completely multiplicative
    x=[0]*(N+1); x[1]=1
    for n in range(2,N+1):
        p=spf[n]; x[n]=x[n//p]*signs[p]
    return x
def energy(x):
    S=0; E=0; w=0
    for m in range(1,N+1):
        S+=x[m]; w+= 1 if False else 0
        E+= (N//m)*S*S
    return E
signs={p:-1 for p in primes}   # Liouville
x=build(signs)
print('Liouville E=',energy(x))
S=0; vals=[]
for m in range(1,N+1):
    S+=x[m]; vals.append(S)
print('max|S|',max(abs(v) for v in vals), 'sum S^2', sum(v*v for v in vals))
# verify with direct formula
E=0
for d in range(1,N+1):
    t=0
    for i in range(d,N+1,d):
        t+=x[i]; E+=t*t
print('direct E=',E)
