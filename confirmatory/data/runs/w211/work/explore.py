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
def show(name,x):
    print(name, energy(x))

show("alt", [1 if i%2 else -1 for i in range(1,N+1)])
show("alt2", [-1 if i%2 else 1 for i in range(1,N+1)])
random.seed(1)
show("rand", [random.choice([1,-1]) for _ in range(N)])
# thue morse
tm=[1 if bin(i).count('1')%2==0 else -1 for i in range(N)]
show("thue", tm)
# tr(A)
tr=0
for d in range(1,N+1):
    M=N//d
    tr+=M*(M+1)//2
print("trA",tr)
# check quadratic form
def A(i,k):
    g=__import__('math').gcd(i,k)
    s=0
    for d in range(1,g+1):
        if g%d==0:
            s+= N//d - max(i,k)//d + 1
    return s
import math
x=[1 if i%2 else -1 for i in range(1,N+1)]
q=tr
for i in range(1,N+1):
    for k in range(i+1,N+1):
        q+=2*A(i,k)*x[i-1]*x[k-1]
print("qform alt", q, energy(x))
