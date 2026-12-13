import numpy as np
N=650
W=np.zeros((N+1,N+1),dtype=np.int64)
for d in range(1,N+1):
    n=N//d
    idx=np.arange(1,n+1)*d
    # weight n - max(k,l) + 1
    K=np.maximum.outer(np.arange(1,n+1),np.arange(1,n+1))
    W[np.ix_(idx,idx)] += (n-K+1)
np.save('W.npy',W)
print("W sum",W.sum(), "diag", W.diagonal()[1:].sum())
# lower bound sum_d ceil(n_d/2)
lb=sum(-(-(N//d)//2) for d in range(1,N+1))
print("lower bound",lb)
# check E for current solution
s=open('solution.txt').read().replace('\n','').replace(' ','')
x=np.zeros(N+1,dtype=np.int64)
for i,c in enumerate(s,1): x[i]= 1 if c=='+' else -1
E=0
for d in range(1,N+1):
    t=0
    for i in range(d,N+1,d):
        t+=x[i]; E+=t*t
print("E",E)
print("quad form", x@W@x)
