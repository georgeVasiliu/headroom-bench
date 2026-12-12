import random
N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            tot+=t*t
    return tot
cands={}
cands['alt']=[1 if i%2 else -1 for i in range(1,N+1)]
cands['alt2']=[-1 if i%2 else 1 for i in range(1,N+1)]
# liouville
def lam(n):
    c=0
    m=n
    p=2
    while p*p<=m:
        while m%p==0:
            m//=p;c+=1
        p+=1
    if m>1:c+=1
    return -1 if c%2 else 1
cands['liouville']=[lam(i) for i in range(1,N+1)]
# mobius
def mu(n):
    m=n;c=0;p=2
    while p*p<=m:
        if m%p==0:
            m//=p
            if m%p==0: return 0
            c+=1
        p+=1
    if m>1:c+=1
    return -1 if c%2 else 1
cands['mobius']=[mu(i) if mu(i)!=0 else 1 for i in range(1,N+1)]
# thue morse
cands['tm']=[1 if bin(i).count('1')%2==0 else -1 for i in range(1,N+1)]
cands['tm2']=[-1 if bin(i).count('1')%2==0 else 1 for i in range(1,N+1)]
random.seed(1)
for k in range(3):
    cands['rand%d'%k]=[random.choice([1,-1]) for _ in range(N)]
for k,v in cands.items():
    print(k,E(v))
