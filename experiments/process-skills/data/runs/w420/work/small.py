import numpy as np, itertools
def E_of(x):
    N=len(x); tot=0; per={}
    for d in range(1,N+1):
        s=0; t=0
        for i in range(d,N+1,d):
            s+=x[i-1]; t+=s*s
        per[d]=t; tot+=t
    return tot,per
b=np.load('best.npy'); N=650
tot,per=E_of(b)
print("best",tot)
print("per d (first 30):",[(d,per[d]) for d in range(1,31)])
print("sum d>100:",sum(v for d,v in per.items() if d>100))
lb=sum(-(-(N//d)//2) for d in range(1,N+1))
print("LB",lb)
# small N exact
for N in [6,8,10,12,14,16,18,20]:
    best=None
    for mask in range(1<<N):
        x=[1 if (mask>>i)&1 else -1 for i in range(N)]
        e,_=E_of(x)
        if best is None or e<best[0]: best=(e,x)
    lb=sum(-(-(N//d)//2) for d in range(1,N+1))
    print(N,best[0],lb,''.join('+' if v==1 else '-' for v in best[1]))
