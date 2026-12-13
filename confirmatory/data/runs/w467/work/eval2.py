import numpy as np
N=650
W=np.load('W.npy')
C=sum((N//d)*(N//d+1)//2 for d in range(1,N+1))
print('C=',C)
def energy(x):
    return int(C + x[1:]@W[1:,1:]@x[1:])
def direct(x):
    E=0; Ed=[]
    for d in range(1,N+1):
        t=0; e=0
        for i in range(d,N+1,d):
            t+=x[i]; e+=t*t
        E+=e; Ed.append(e)
    return E,Ed
def tm(n): return 1 if bin(n).count('1')%2==0 else -1
x=np.zeros(N+1,dtype=np.int64); x[1:]=[tm(i-1) for i in range(1,N+1)]
E,Ed=direct(x)
print('TM_i-1 direct',E,'formula',energy(x))
print('lower bound',sum((N//d+1)//2 for d in range(1,N+1)))
lb=[(N//d+1)//2 for d in range(1,N+1)]
excess=sorted(((Ed[d-1]-lb[d-1],d) for d in range(1,N+1)),reverse=True)
print('worst excess:',excess[:20])
print('sum excess', sum(e-l for e,l in zip(Ed,lb)))
# spectrum
M=W[1:,1:].copy().astype(np.float64)
for i in range(N): M[i,i]=sum((N//d)-(i+1)//d+1 for d in range(1,i+2) if (i+1)%d==0)
ev=np.linalg.eigvalsh(M)
print('lambda_min',ev[0],'lambda_max',ev[-1])
print('650*lambda_min',650*ev[0])
np.save('M.npy',M)
