import sys, math
N=650
def E(x):
    x=[0]+x
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; e+=t*t
    return e
def A_lb():
    return sum(1 for d in range(1,N+1) for m in range(1,N//d+1) if m%2==1)
print("A lower bound:", A_lb())
cands={}
cands['alt']=[1 if i%2==1 else -1 for i in range(1,N+1)]
cands['v2']=[(-1)**( (i & -i).bit_length()-1 ) for i in range(1,N+1)]
def s2(n): return bin(n).count('1')
cands['thue']=[(-1)**s2(i) for i in range(1,N+1)]
def Omega(n):
    c=0; d=2
    while d*d<=n:
        while n%d==0: n//=d; c+=1
        d+=1
    if n>1: c+=1
    return c
cands['liouville']=[(-1)**Omega(i) for i in range(1,N+1)]
for name,x in cands.items():
    print(name, E(x))
