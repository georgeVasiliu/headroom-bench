import sys, random, itertools
N=20
def score(L):
    n=len(L); cnt=0
    for r in range(n):
        a=L[r]
        for s in range(r+1,n):
            b=L[s]
            for c1 in range(n):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,n):
                    if a[c2]==y and b[c2]==x: cnt+=1
    return cnt
def show(L,name):
    print(name, score(L))

# group tables
def grouptab(op,n):
    return [[op(r,c) for c in range(n)] for r in range(n)]
show(grouptab(lambda r,c:(r+c)%20,20),"Z20")
show(grouptab(lambda r,c:(r+c)%10*1 if False else ((r%10+c%10)%10, (r//10+c//10)%2),20) if False else grouptab(lambda r,c:(r+c)%20,20),"dup")
# D20: (i,eps) with i in Z10, eps in {0,1}: (i,e)(j,f)=(i+(-1)^e j, e+f)
def D20(r,c):
    i,e=divmod(r,2); j,f=divmod(c,2)
    if e==0: return ((i+j)%10)*2+((e+f)%2)
    else: return ((i-j)%10)*2+((e+f)%2)
show(grouptab(D20,20),"D20")
# Z10 x Z2
def Z10Z2(r,c):
    i,e=divmod(r,2); j,f=divmod(c,2)
    return ((i+j)%10)*2+((e+f)%2)
show(grouptab(Z10Z2,20),"Z10xZ2")
# V4 x Z5 with f=0 (isomorphic Z2xZ10) -> 300
def A4(r,c): return r^c
def GD(f):
    L=[[0]*20 for _ in range(20)]
    for a in range(4):
        for i in range(5):
            for b in range(4):
                for k in range(5):
                    L[a*5+i][b*5+k]= A4(a,b)*5 + (i+k+f(a,b))%5
    return L
show(GD(lambda a,b:0),"V4xZ5 f=0")
import random
best=0;bf=None
for t in range(300):
    f=[[random.randrange(5) for _ in range(4)] for _ in range(4)]
    s=score(GD(lambda a,b,f=f: f[a][b]))
    if s>best: best=s;bf=f
print("best random f:",best)
