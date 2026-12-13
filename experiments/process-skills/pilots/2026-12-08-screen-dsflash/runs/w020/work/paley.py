import itertools, sys
q=23
def chi(a):
    a%=q
    if a==0: return 0
    # Legendre symbol
    v=pow(a,(q-1)//2,q)
    return 1 if v==1 else -1
Q=[[chi(i-j) for j in range(q)] for i in range(q)]
# S skew order 24: [[0, 1^T],[-1,Q]]
n=24
S=[[0]*n for _ in range(n)]
for j in range(1,n): S[0][j]=1; S[j][0]=-1
for i in range(q):
    for j in range(q):
        S[i+1][j+1]=Q[i][j]
H=[[ (1 if i==j else 0)+S[i][j] for j in range(n)] for i in range(n)]
# check
def matmul(A,B):
    n=len(A);m=len(B[0]);k=len(B)
    return [[sum(A[i][t]*B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]
HH=matmul(H,[[H[j][i] for j in range(n)] for i in range(n)])
assert all(HH[i][j]==(24 if i==j else 0) for i in range(n) for j in range(n)), "not hadamard"
C=[[H[i][j] for j in range(1,n)] for i in range(1,n)]
sys.path.insert(0,'.')
from verify import exact_det
print("det C", exact_det(C))
print("diag C", set(C[i][i] for i in range(23)))
M=[[0 if i==j else C[i][j] for j in range(23)] for i in range(23)]
print("det M (core zeroed)", exact_det(M))
open('core23.txt','w').write("\n".join(" ".join(str(M[i][j]) for j in range(23)) for i in range(23))+"\n")
