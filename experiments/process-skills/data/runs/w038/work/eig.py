import numpy as np
N=650
A=np.zeros((N,N))
for i in range(1,N+1):
    for j in range(1,N+1):
        a,b=min(i,j),max(i,j)
        g=np.gcd(i,j)
        s=0
        for d in range(1,g+1):
            if g%d==0:
                s+= N//d - b//d + 1
        A[i-1,j-1]=s
w=np.linalg.eigvalsh(A)
print("min eig",w[0],"-> LB E>=",w[0]*N)
print("max eig",w[-1])
