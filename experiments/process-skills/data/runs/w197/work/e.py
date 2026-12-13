import random,sys
N=650
def energy(x):  # x[1..N]
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
def liouville(n):
    # lambda(n)=(-1)^Omega(n)
    c=0; m=n; p=2
    while p*p<=m:
        while m%p==0: m//=p; c+=1
        p+=1
    if m>1: c+=1
    return -1 if c%2 else 1
def tm(n):
    return -1 if bin(n).count('1')%2 else 1
x=[0]+[1 if i%2 else -1 for i in range(1,N+1)]
print("alt",energy(x))
x=[0]+[random.choice([1,-1]) for i in range(1,N+1)]
print("rand",energy(x))
x=[0]+[liouville(i) for i in range(1,N+1)]
print("liouville",energy(x))
x=[0]+[tm(i) for i in range(1,N+1)]
print("thuemorse",energy(x))
# lower bound
lb=0
for d in range(1,N+1):
    L=N//d; lb+=(L+1)//2
print("LB",lb)
