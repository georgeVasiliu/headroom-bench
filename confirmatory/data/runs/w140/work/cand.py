import math
N=650
def E(x):
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            e+=t*t
    return e
def show(name,x):
    print(name, E(x))

# alternating
show("alt+",[1 if i%2==0 else -1 for i in range(1,N+1)])
# thue-morse
show("thue",[1 if bin(i).count('1')%2==0 else -1 for i in range(1,N+1)])
# rudin-shapiro: (-1)^(#11 in binary)
def rs(n):
    c=0
    b=bin(n)[2:]
    for i in range(len(b)-1):
        if b[i]=='1' and b[i+1]=='1': c+=1
    return 1 if c%2==0 else -1
show("rudin",[rs(i) for i in range(1,N+1)])
# liouville
spf=list(range(N+1))
for i in range(2,int(N**0.5)+1):
    if spf[i]==i:
        for j in range(i*i,N+1,i):
            if spf[j]==j: spf[j]=i
def liou(n):
    c=0
    while n>1:
        p=spf[n]
        while n%p==0: n//=p; c+=1
    return 1 if c%2==0 else -1
show("liouville",[liou(i) for i in range(1,N+1)])
# legendre chi_4
def chi4(n):
    if n%2==0: return 1
    return 1 if n%4==1 else -1
show("chi4*?",[chi4(i) for i in range(1,N+1)])
# paperfolding
def pf(n):
    # (-1)^{number of ... } regular paperfolding
    k=0
    n2=n
    # paperfolding seq: a(n)=(-1)^{?}
    return 1
# random
import random
random.seed(1)
show("random",[random.choice([1,-1]) for i in range(N)])
