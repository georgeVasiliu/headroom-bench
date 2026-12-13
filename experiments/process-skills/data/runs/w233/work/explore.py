import numpy as np
N=650
def E(x):
    x=[0]+list(x)
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; tot+=t*t
    return tot
def byd(x):
    x=[0]+list(x)
    out={}
    for d in range(1,N+1):
        t=0;s=0
        for i in range(d,N+1,d):
            t+=x[i]; s+=t*t
        out[d]=s
    return out
cands={}
cands['alt']=[1 if n%2==1 else -1 for n in range(1,N+1)]
cands['++--']=[1 if (n//2)%2==0 else -1 for n in range(1,N+1)]
cands['+^3-^3']=[1 if ((n-1)//3)%2==0 else -1 for n in range(1,N+1)]
cands['v2']=[(-1)**(n & -n).bit_length() for n in range(1,N+1)]
cands['thue']=[(-1)**bin(n).count('1') for n in range(1,N+1)]
def rudin(n):
    # Rudin-Shapiro
    a=[1]
    b=[1]
    for i in range(1,11):
        a,b=a+[b[i-1] for i in range(len(a))], a+[-b[i-1] for i in range(len(a))]
    return a
rs=rudin(0)[:N]
cands['rudin']=rs
rng=np.random.default_rng(1)
cands['rand']=[1 if v>0.5 else -1 for v in rng.random(N)]
for k,v in cands.items():
    print(k, E(v))
b=byd(cands['alt'])
print('alt by d:', [(d,b[d]) for d in range(1,17)])
