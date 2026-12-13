import numpy as np
N=650; n=np.arange(1,N+1)
def energy_batch(X):
    E=np.zeros(X.shape[0])
    for d in range(1,N+1):
        S=np.cumsum(X[:,d-1::d],axis=1); E+=np.einsum('ij,ij->i',S,S)
    return E
best=(1e18,None)
for c in [2.3125,3.6875,2.817,2.8433333,1.6875,1.3125,0.6875,3.3125,1.817,1.124]:
    al=np.linspace(c-0.02,c+0.02,3001)
    for beta in [0.5]:
        X=1.0-2.0*(np.floor(np.outer(al,n)+beta)%2)
        E=energy_batch(X); i=int(np.argmin(E))
        if E[i]<best[0]: best=(E[i],(al[i],beta))
        print(round(c,4),E[i],al[i])
print("BEST",best)
a,b=best[1]
al=np.linspace(a-0.002,a+0.002,4001)
for beta in np.linspace(0.0,1.0,41):
    X=1.0-2.0*(np.floor(np.outer(al,n)+beta)%2)
    E=energy_batch(X); i=int(np.argmin(E))
    if E[i]<best[0]: best=(E[i],(al[i],beta)); print("fine",E[i],al[i],beta)
print("BEST2",best)
a,b=best[1]
x=[1 if int(np.floor(nn*a+b))%2==0 else -1 for nn in n]
open('/work/sturm.txt','w').write(''.join('+' if v>0 else '-' for v in x)+'\n')
