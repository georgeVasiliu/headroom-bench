import sys, random, itertools

def score(L):
    n=len(L); cnt=0
    for r1 in range(n):
        a=L[r1]
        posA=[0]*n
        for c in range(n): posA[a[c]]=c
        for r2 in range(r1+1,n):
            b=L[r2]; k=0
            for c in range(n):
                cp=posA[b[c]]
                if b[cp]==a[c]: k+=1
            cnt+=k//2
    return cnt

def check(L):
    n=len(L)
    for r in range(n):
        assert sorted(L[r])==list(range(n))
    for c in range(n):
        assert sorted(L[r][c] for r in range(n))==list(range(n))
    return True

def prod(A,B):
    # L[(a,i)][(b,j)] = (A[a][b], B[i][j])
    m=len(A); k=len(B)
    return [[A[a][b]*k+B[i][j] for b in range(m) for j in range(k)] for a in range(m) for i in range(k)]

def cyc(n,add=1):
    return [[(r*add+c)%n for c in range(n)] for r in range(n)]

def dihedral(n):
    # D_{2m} with n=2m: elements r^i s^j ; multiplication
    m=n//2
    # represent g=(i,j) i in Z_m, j in {0,1}; (i,j)*(k,l) = (i+(-1)^j k, j+l)
    def mul(g,h):
        i,j=g; k,l=h
        return ((i + (k if j==0 else -k))%m, (j+l)%2)
    # left regular: L[g][h] = index of g*h
    els=[(i,j) for i in range(m) for j in range(2)]
    idx={e:t for t,e in enumerate(els)}
    return [[idx[mul(g,h)] for h in els] for g in els]

def abelian(mods):
    # direct product of cyclic groups
    els=list(itertools.product(*[range(x) for x in mods]))
    idx={e:t for t,e in enumerate(els)}
    return [[idx[tuple((a+b)%m for a,b,m in zip(g,h,mods))] for h in els] for g in els]

if __name__=='__main__':
    for name,L in [('Z20',cyc(20)),('D20',dihedral(20)),('Z2xZ10',abelian([2,10])),('Z4xZ5',abelian([4,5])),('Z2xZ2xZ5',abelian([2,2,5]))]:
        check(L); print(name,score(L))
    for name,L in [('Z10',cyc(10)),('D10',dihedral(10)),('Z2xZ5',abelian([2,5]))]:
        check(L); print(name,score(L))
    K4=abelian([2,2]); D10=dihedral(10); Z2=cyc(2); Z5=cyc(5)
    print('K4',score(K4),'Z2',score(Z2))
    print('prod K4 Z5',score(prod(K4,Z5)))
    print('prod D10 Z2',score(prod(D10,Z2)))
    print('prod Z10 Z2',score(prod(Z10,Z2)))
    print('prod Z5 K4',score(prod(Z5,K4)))
