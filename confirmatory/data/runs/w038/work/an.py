import numpy as np
N=650
def E(x):  # x list 1-indexed
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; tot+=t*t
    return tot
x=[0]+[1]*N
# alternating
a=[0]+[1 if i%2==1 else -1 for i in range(1,N+1)]
print("alt",E(a))
# random best of many
best=10**9;bs=None
rng=np.random.default_rng(1)
for _ in range(300):
    s=[0]+list(rng.choice([-1,1],N))
    e=E(s)
    if e<best: best=e;bs=s
print("rand",best)
# thue morse
tm=[0]+[1 if bin(i).count('1')%2==0 else -1 for i in range(1,N+1)]
print("tm",E(tm))
# liouville: (-1)^Omega
def liou(n):
    c=0;m=n;p=2
    while p*p<=m:
        while m%p==0: m//=p;c+=1
        p+=1
    if m>1:c+=1
    return 1 if c%2==0 else -1
lv=[0]+[liou(i) for i in range(1,N+1)]
print("liouville",E(lv))
# mobius-ish: squarefree
# lower bound
lb=sum(( (N//d)+1)//2 for d in range(1,N+1))
print("trivial LB",lb)
print("sum L",sum(N//d for d in range(1,N+1)))
