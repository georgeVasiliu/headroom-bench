import random
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            E+=t*t
    return E
# lower bound
LB=sum(-(-(N//d)//2) for d in range(1,N+1))
print("LB per-d min sum:",LB)
print("num pairs", sum(N//d for d in range(1,N+1)))
# alternating
alt=[1 if i%2==1 else -1 for i in range(1,N+1)]
print("alt",energy(alt))
# period 4 +,-,-,+
p4=[(-1)**((i*(i-1))//2) for i in range(1,N+1)]
print("period4",energy(p4))
# random average
import statistics
es=[]
random.seed(1)
for _ in range(20):
    x=[random.choice([1,-1]) for _ in range(N)]
    es.append(energy(x))
print("random mean",statistics.mean(es), "min",min(es))
# liouville
def liou(n):
    r=1
    m=n
    p=2
    while p*p<=m:
        while m%p==0:
            m//=p; r=-r
        p+=1
    if m>1: r=-r
    return r
L=[liou(i) for i in range(1,N+1)]
print("liouville",energy(L))
# (-1)^v2
def v2(n):
    c=0
    while n%2==0: n//=2;c+=1
    return c
V=[(-1)**v2(i) for i in range(1,N+1)]
print("(-1)^v2",energy(V))
