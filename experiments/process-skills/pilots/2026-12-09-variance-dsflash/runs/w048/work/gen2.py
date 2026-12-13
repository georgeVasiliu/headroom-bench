import sys
def dihedral(n):
    # D_n for n even: elements (i,j) i in Z_{n/2}, j in Z2; (i,j)*(k,l)=(i+(-1)^j k mod n/2, j^l)
    m=n//2
    els=[(i,j) for j in range(2) for i in range(m)]
    idx={e:k for k,e in enumerate(els)}
    return [[idx[((i+(k if j==0 else -k))%m, j^l)] for (k,l) in els] for (i,j) in els]
def double(A):
    # L[(a,i)][(b,j)] = (A[a][b], i^j)  with g=0 (alpha=beta=0)
    m=len(A); N=2*m
    return [[A[a//2][b//2]*2 + ((a%2)^(b%2)) for b in range(N)] for a in range(N)]
def wr(L,p):
    open(p,'w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
wr(dihedral(10),'/work/d10.txt')
wr(double(dihedral(10)),'/work/dbl10.txt')
