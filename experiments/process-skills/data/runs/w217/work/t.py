N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]
            tot+=t*t
    return tot
import math
# lower bound: per d, min sum of prefix squares for length n is ceil(n/2)
LB=0
for d in range(1,N+1):
    n=N//d
    LB+=(n+1)//2
print("LB",LB, "score", 10**9//LB)
# v2 thue-morse
def v2(i):
    c=0
    while i%2==0:
        c+=1;i//=2
    return c
x=[1 if v2(i)%2==0 else -1 for i in range(1,N+1)]
e=E(x)
print("v2TM",e,10**9//e)
# paperfolding / other: x_i = (-1)^{s_2(i)}
x2=[1 if bin(i).count('1')%2==0 else -1 for i in range(1,N+1)]
print("TM",E(x2))
import random
random.seed(1)
x3=[random.choice([1,-1]) for _ in range(N)]
print("rand",E(x3))
