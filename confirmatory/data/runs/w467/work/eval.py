import numpy as np, sys
N=650
W=np.load('W.npy')
x1=np.zeros(N+1,dtype=np.int64)
def energy(x):
    return int(4321 + x[1:]@W[1:,1:]@x[1:])
def direct(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
def tm(n):
    return 1 if bin(n).count('1')%2==0 else -1
cands={}
x=np.zeros(N+1,dtype=np.int64); x[1:]=[tm(i) for i in range(1,N+1)]; cands['TM_i']=x
x=np.zeros(N+1,dtype=np.int64); x[1:]=[tm(i-1) for i in range(1,N+1)]; cands['TM_i-1']=x
x=np.zeros(N+1,dtype=np.int64); x[1:]=[tm(i)*(1 if i%2 else -1) for i in range(1,N+1)]; cands['TM*alt']=x
x=np.zeros(N+1,dtype=np.int64); x[1:]=[tm(i-1)*(1 if i%2 else -1) for i in range(1,N+1)]; cands['TMsh*alt']=x
# paperfolding
def pf(n):
    # regular paperfolding sequence: (-1)^{?}
    # use: a(n)=(-1)^{nu(n+1)} where nu = number of trailing zeros... let's use several
    return 0
x=np.zeros(N+1,dtype=np.int64); x[1:]=[tm(i) for i in range(1,N+1)]
for k,v in cands.items():
    print(k, energy(v), direct(v))
