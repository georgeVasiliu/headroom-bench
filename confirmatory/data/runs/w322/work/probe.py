import numpy as np, random
N=650
def E(x):
    x=[0]+list(x); tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; tot+=t*t
    return tot
def alt(): return [1 if i%2==0 else -1 for i in range(1,N+1)]
def tm():
    return [1 if bin(i).count('1')%2==0 else -1 for i in range(1,N+1)]
def tm2():  # (-1)^(i - s2(i)) = (-1)^i * tm
    return [ (1 if bin(i).count('1')%2==0 else -1)*(1 if i%2==0 else -1) for i in range(1,N+1)]
def rs():
    # Rudin-Shapiro: r_i = (-1)^{# of '11' in binary of i}
    out=[]
    for i in range(1,N+1):
        b=bin(i)[2:]
        out.append(-1 if b.count('11')%2 else 1)
    return out
for name,f in [('alt',alt),('tm',tm),('tm2',tm2),('rs',rs)]:
    print(name, E(f()))
best=min(E([random.choice([1,-1]) for _ in range(N)]) for _ in range(200))
print('rand200', best)
