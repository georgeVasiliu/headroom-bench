import numpy as np, random
N=650
rows=[]
for d in range(1,N+1):
    r=np.zeros(N)
    for m in range(1,N//d+1):
        r[d-1+(m-1)*d]=1.0
        rows.append(r.copy())
A=np.array(rows)
Q=A.T@A
print("Q shape",Q.shape)
w=np.linalg.eigvalsh(Q)
print("lambda_min",w[0],"second",w[1],"third",w[2],"max",w[-1])
print("LB parity",sum(-(-(N//d)//2) for d in range(1,N+1)), "eigbound",650*w[0])
np.save('Q.npy',Q)
