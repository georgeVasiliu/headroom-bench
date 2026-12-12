import numpy as np, itertools
N=650
# build V columns indicator
A=np.zeros((N,N))
for d in range(1,N+1):
    idx=np.arange(d,N+1,d)
    M=len(idx)
    # for each m, v = indicator of first m entries of idx
    # A += sum_m v v^T ; v v^T entries: for i,j in idx[:m] -> 1
    # so A[i][j] += #{m: m>= max(pos_i,pos_j)+1} = M - max(pos_i,pos_j)
    pos=np.arange(1,M+1)
    mx=np.maximum.outer(pos,pos)
    A[np.ix_(idx-1,idx-1)] += (M-mx+1)
A=(A+A.T)/2
np.save('A.npy',A)
def energy(x):
    E=0
    for d in range(1,N+1):
        s=0
        for i in range(d,N+1,d):
            s+=x[i-1]; E+=s*s
    return E
def E2(x):
    return int(x@A@x)
cands={}
cands['alt']=np.array([1 if i%2 else -1 for i in range(1,N+1)])
cands['ppmm']=np.array([1 if i%4 in (1,2) else -1 for i in range(1,N+1)])
cands['tm']=np.array([(-1)**bin(i).count('1') for i in range(1,N+1)])
rng=np.random.default_rng(0)
cands['rand']=rng.choice([-1,1],N)
for k,v in cands.items():
    print(k,energy(v),E2(v))
w,V=np.linalg.eigh(A)
print('eigmin',w[:5],'max',w[-3:])
print('LB',w[0]*N)
np.save('eigvec.npy',V[:,0])
