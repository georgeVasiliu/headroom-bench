import numpy as np, random
N=650
def energy(x):
    x=[0]+list(x)
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
s=''.join(c for c in open('solution.txt').read() if c in '+-')
x=[1 if c=='+' else -1 for c in s]
print('current E', energy(x))
alt=[1 if i%2==1 else -1 for i in range(N)]
print('alt E', energy(alt))
tm=[1 if bin(i).count('1')%2==0 else -1 for i in range(N)]
print('thuemorse E', energy(tm))
random.seed(1)
r=[random.choice([1,-1]) for i in range(N)]
print('random E', energy(r))
# lower bound sum_d ceil(M_d/2)
lb=sum(-(-(N//d)//2) for d in range(1,N+1))
print('LB',lb)
# build A
A=np.zeros((N,N),dtype=np.int64)
for d in range(1,N+1):
    M=N//d
    for m in range(1,M+1):
        # v: indices d,2d,...,md
        v=np.zeros(N,dtype=np.int64); v[d-1::d][:m]=1
        A+=np.outer(v,v)
np.save('A.npy',A)
xarr=np.array(x,dtype=np.int64)
print('quad', xarr@A@xarr)
print('diag0..10',A.diagonal()[:10])
