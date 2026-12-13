import numpy as np
N=650
c=np.zeros((N+1,N+1))
for d in range(1,N+1):
    Nd=N//d
    for i in range(1,Nd+1):
        for j in range(1,Nd+1):
            c[i*d][j*d]+= Nd-max(i,j)+1
def E(x):
    # x index 0 unused
    tot=0
    for i in range(1,N+1):
        for j in range(1,N+1):
            tot+=c[i][j]*x[i]*x[j]
    return tot
import random
random.seed(1)
x=[0]+[random.choice([1,-1]) for _ in range(N)]
print("random E", E(x))
print("diag sum", sum(c[i][i] for i in range(1,N+1)))
ev=np.linalg.eigvalsh(c[1:,1:])
print("eigs min", ev[:5], "max", ev[-3:])
