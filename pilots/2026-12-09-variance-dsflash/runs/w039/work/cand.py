import itertools, random

def det_exact(M):
    n=len(M)
    M=[row[:] for row in M]
    sign=1; prev=1
    for k in range(n-1):
        if M[k][k]==0:
            piv=-1
            for i in range(k+1,n):
                if M[i][k]!=0: piv=i;break
            if piv<0: return 0
            M[k],M[piv]=M[piv],M[k]; sign=-sign
        mk=M[k]
        for i in range(k+1,n):
            mi=M[i]
            for j in range(k+1,n):
                mi[j]=(mi[j]*mk[k]-mi[k]*mk[j])//prev
        prev=mk[k]
    return sign*M[n-1][n-1]

q=23
# quadratic residues mod 23
res=set((x*x)%q for x in range(1,q))
def chi(x):
    x%=q
    if x==0: return 0
    return 1 if x in res else -1
Q=[[chi(i-j) for j in range(q)] for i in range(q)]
# S = [[0,1^T],[-1,Q]] order 24
n=24
S=[[0]*n for _ in range(n)]
for j in range(1,n): S[0][j]=1; S[j][0]=-1
for i in range(q):
    for j in range(q): S[i+1][j+1]=Q[i][j]
print("S conference check: S S^T == 23 I:", all(sum(S[i][k]*S[j][k] for k in range(n))==(23 if i==j else 0) for i in range(n) for j in range(n)))
print("det S", det_exact(S))
# Hadamard H=I+S
H=[[S[i][j]+(1 if i==j else 0) for j in range(n)] for i in range(n)]
print("H entries", set(v for r in H for v in r))
# delete row 0 col 0 -> H'
Hp=[[H[i][j] for j in range(1,n)] for i in range(1,n)]
print("det Hp", det_exact(Hp), "24^11=",24**11)
# zero the diagonal
M=[[0 if i==j else Hp[i][j] for j in range(23)] for i in range(23)]
print("det Hp-diag", det_exact(M))
# also: delete other row/col and zero diag
for r in range(n):
    for c in range(n):
        Hc=[[H[i][j] for j in range(n) if j!=c] for i in range(n) if i!=r]
        Mc=[[0 if i==j else Hc[i][j] for j in range(23)] for i in range(23)]
        d=det_exact(Mc)
        if abs(d)>10**14: print("r,c",r,c,"det",d)
