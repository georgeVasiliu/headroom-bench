import sys
N=650
def E(x):
    x=[0]+list(x)
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]
            tot+=t*t
    return tot
def rows(x):
    x=[0]+list(x)
    out=[]
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]
            out.append(t*t)
    return out
# candidates
alt=[1 if i%2 else -1 for i in range(1,N+1)]
tm=[1 if bin(i).count('1')%2==0 else -1 for i in range(1,N+1)]
import random
random.seed(1)
rnd=[random.choice([1,-1]) for _ in range(N)]
# paperfolding: parity of number of 11 in binary
def pf(n):
    c=0
    b=bin(n)[2:]
    c=sum(1 for i in range(len(b)-1) if b[i:i+2]=='11')
    return 1 if c%2==0 else -1
pfold=[pf(i) for i in range(1,N+1)]
# rudin-shapiro
def rs(n):
    # r_n = (-1)^{number of 11 in binary}
    return pf(n)
print("alt",E(alt))
print("tm",E(tm))
print("rnd",E(rnd))
print("pf",E(pfold))
