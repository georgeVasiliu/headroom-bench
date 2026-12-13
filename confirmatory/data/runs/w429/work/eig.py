import numpy as np
N=650
A=np.zeros((N,N))
for d in range(1,N+1):
    idx=list(range(d,N+1,d)); L=len(idx)
    # P: L x N prefix sums; A += P^T P
    for a in range(L):
        for b in range(a,L):
            A[idx[a]-1,idx[b]-1]+= (L-b)
            if a!=b: A[idx[b]-1,idx[a]-1]+= (L-b)
w=np.linalg.eigvalsh(A)
print("lambda_min",w[0],"*650 =",w[0]*650, "lambda_1",w[1]*650, w[2]*650, w[3]*650)
print("top",w[-5:])
np.save('A.npy',A)
# check with the best solution
s=[c for c in open('best.txt').read() if c in '+-']
x=np.array([1 if c=='+' else -1 for c in s],float)
print("E of best via A:", x@A@x)
