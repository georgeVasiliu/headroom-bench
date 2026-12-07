import numpy as np, itertools, sys, os
def cnt(L):
    L=np.asarray(L); n=len(L); inv=np.argsort(L,axis=1); tot=0
    for r1 in range(n):
        tau=inv[:,L[r1]]; t2=np.take_along_axis(tau,tau,axis=1); tot+=int((t2==np.arange(n)).sum())-n
    return tot//4
def prod(A,B):
    A=np.asarray(A);B=np.asarray(B); a=len(A); b=len(B); L=np.zeros((a*b,a*b),int)
    for i in range(a):
        for j in range(a): L[i*b:(i+1)*b,j*b:(j+1)*b]=A[i][j]*b+B
    return L
def Z(n): return np.array([[(r+c)%n for c in range(n)] for r in range(n)])
def E(k):
    n=2**k; return np.array([[r^c for c in range(n)] for r in range(n)])
lines=[(0,1,3),(1,2,4),(2,3,5),(3,4,6),(4,5,0),(5,6,1),(6,0,2)]
F=[[0]*7 for _ in range(7)]
for i in range(7): F[i][i]=i
for l in lines:
    for a,b,c in itertools.permutations(l): F[a][b]=c
# best order-5 square (4 intercalates): search by brute force over isotopy-ish random
Q5a=Z(5)
print('Z2^2 x Z5',cnt(prod(E(2),Z(5))),'Z2 x Z10',cnt(prod(E(1),Z(10))),'Z20',cnt(Z(20)))
print('Z2xZ9',cnt(prod(E(1),Z(9))),'Z2 x Z3xZ3',cnt(prod(E(1),prod(Z(3),Z(3)))),'Z2^2xZ3 (12)',cnt(prod(E(2),Z(3))),'Z2xFano(14)',cnt(prod(E(1),F)),'E3xZ3 (24)',cnt(prod(E(3),Z(3))),'Z2xZ11',cnt(prod(E(1),Z(11))),'E2 x Fano (28)',cnt(prod(E(2),F)))
def save(L,fn): open(fn,'w').write('\n'.join(' '.join(map(str,r)) for r in L.tolist())+'\n')
save(prod(E(2),Z(5)),'intercal/e2z5.txt'); save(prod(E(1),Z(9)),'intercal/z2z9.txt'); save(prod(E(1),Z(11)),'intercal/z2z11.txt')
