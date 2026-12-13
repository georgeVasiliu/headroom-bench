import numpy as np
N=650
n=np.arange(1,N+1)
def energy_batch(X):
    # X: (K,N) +-1 float
    K=X.shape[0]; E=np.zeros(K)
    for d in range(1,N+1):
        S=np.cumsum(X[:,d-1::d],axis=1)
        E+=np.einsum('ij,ij->i',S,S)
    return E
best=(1e18,None)
for lo,hi,K in [(2.0,3.0,6000),(3.0,4.0,6000)]:
    alphas=np.linspace(lo,hi,K,endpoint=False)
    for beta in [0.0,0.25,0.5,0.75]:
        A=(np.floor(np.outer(alphas,n)+beta)%2)
        X=1.0-2.0*A
        E=energy_batch(X)
        i=int(np.argmin(E))
        if E[i]<best[0]: best=(E[i],(alphas[i],beta))
        print(lo,hi,beta,E[i],alphas[i])
print("BEST",best)
