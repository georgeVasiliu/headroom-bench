import sys

def dihedral(m):
    # D_{2m}: elements (k,j) k in Z_m, j in Z_2 ; (k1,j1)*(k2,j2)=(k1+(-1)^j1 k2, j1^j2)
    els=[(k,j) for j in range(2) for k in range(m)]
    idx={e:i for i,e in enumerate(els)}
    n=len(els)
    T=[[0]*n for _ in range(n)]
    for a,(k1,j1) in enumerate(els):
        for b,(k2,j2) in enumerate(els):
            k=(k1 + (k2 if j1==0 else -k2))%m
            T[a][b]=idx[((k,j1^j2))]
    return T

def prod(A,B):
    a=len(A); b=len(B)
    return [[A[i//b][j//b]*b + B[i%b][j%b] for j in range(a*b)] for i in range(a*b)]

def write(T,path):
    with open(path,'w') as f:
        for row in T:
            f.write(' '.join(map(str,row))+'\n')

# order 10: D_10 (dihedral order 10)
D10=dihedral(5)
write(D10,'/work/d10.txt')
# order 20: D_10 x Z_2
Z2=[[0,1],[1,0]]
write(prod(D10,Z2),'/work/d10z2.txt')
# order 20: D_20
write(dihedral(10),'/work/d20.txt')
print('ok')
