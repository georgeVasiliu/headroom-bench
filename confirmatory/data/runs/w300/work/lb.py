N=650
print("parity LB", sum((N//d+1)//2 for d in range(1,N+1)))
import numpy as np
A=np.zeros((N+1,N+1))
for d in range(1,N+1):
    M=N//d
    for i in range(1,M+1):
        for j in range(1,M+1):
            A[i*d][j*d]+=M-max(i,j)+1
ev=np.linalg.eigvalsh(A[1:,1:])
print("lambda_min",ev[0],"n*lam",650*ev[0])
print("lambda_max",ev[-1])
