import random
N=650
def E(x):  # x list 1-indexed
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; tot+=t*t
    return tot
L={d:N//d for d in range(1,N+1)}
C=sum(l*(l+1)//2 for l in L.values())
LB=sum((l+1)//2 for l in L.values())
print("C",C,"LB",LB)
print("random E", E([0]+[random.choice([1,-1]) for _ in range(N)]))
print("alt E", E([0]+[(1 if i%2 else -1) for i in range(1,N+1)]))
def tm(n): return 1 if bin(n).count('1')%2==0 else -1
print("thuemorse E", E([0]+[tm(i) for i in range(1,N+1)]))
def liou(n):
    c=0;p=2
    while p*p<=n:
        while n%p==0: n//=p;c+=1
        p+=1
    if n>1:c+=1
    return -1 if c%2 else 1
print("liouville E", E([0]+[liou(i) for i in range(1,N+1)]))
