import random, math
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            E+=t*t
    return E
s=open('solution.txt').read().replace('\n','').replace(' ','')
x=[1 if c=='+' else -1 for c in s]
print(len(x), energy(x))
# random
random.seed(1)
best=10**9
for _ in range(50):
    y=[random.choice([1,-1]) for _ in range(N)]
    e=energy(y)
    best=min(best,e)
print('random best',best)
# alternating
y=[1 if i%2==0 else -1 for i in range(N)]
print('alt',energy(y))
# liouville
def liouville(n):
    lam=[1]*(n+1)
    spf=list(range(n+1))
    for i in range(2,n+1):
        if spf[i]==i:
            for j in range(i,n+1,i):
                if spf[j]==j: spf[j]=i
    lam=[1]*(n+1)
    for i in range(2,n+1):
        p=spf[i]; m=i//p
        lam[i]=-lam[m]
    return lam[1:]
y=liouville(N)
print('liouville',energy(y), y[:20])
# mertens check
A=0;pref=[]
for v in y: A+=v;pref.append(A)
print('max |A|',max(abs(a) for a in pref))
print('sum floor(N/m)A^2',sum((N//(m+1))*pref[m]**2 for m in range(N)))
