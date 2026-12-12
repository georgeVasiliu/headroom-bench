import numpy as np
N=650
# W[i][j] for i<j (1-indexed): sum_{d | gcd(i,j)} (floor(N/d) - j/d + 1)
W=np.zeros((N+1,N+1),dtype=np.int64)
for d in range(1,N+1):
    K=N//d
    # l from 2..K, k<l: coefficient (K-l+1) for pair (k*d, l*d)
    for l in range(2,K+1):
        c=K-l+1
        j=l*d
        # k=1..l-1
        W[d:j:d, j] += c
for i in range(1,N+1):
    for j in range(i+1,N+1):
        W[j,i]=W[i,j]
np.save('W.npy',W)
print("W built", W.sum())
