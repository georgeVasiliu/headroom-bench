import numpy as np
N=650
K=np.zeros((N,N),dtype=np.int64)
for d in range(1,N+1):
    L=N//d; idx=np.arange(d,N+1,d); k=idx//d
    K[np.ix_(idx-1,idx-1)]+=L-np.maximum.outer(k,k)+1
Kd=np.diag(K).copy()
K.astype(np.int32).tofile('K.bin'); Kd.astype(np.int32).tofile('Kd.bin')
print(K.max(),Kd.max())
