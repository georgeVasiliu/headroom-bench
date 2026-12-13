import itertools, random

N=20

def score(L):
    n=len(L); cnt=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,n):
                    if a[c2]==y and b[c2]==x: cnt+=1
    return cnt

def is_latin(L):
    n=len(L)
    for r in L:
        if len(set(r))!=n: return False
    for c in range(n):
        if len(set(L[r][c] for r in range(n)))!=n: return False
    return True

def write(L,path='solution.txt'):
    with open(path,'w') as f:
        for r in L: f.write(' '.join(map(str,r))+'\n')

def cyclic(n):
    return [[(i+j)%n for j in range(n)] for i in range(n)]

def group_table(gmul, elems):
    idx={e:i for i,e in enumerate(elems)}
    return [[idx[gmul(a,b)] for b in elems] for a in elems]

# dihedral of order 20: elements (i,e) i in Z10, e in {0,1}; mult (i,e)*(j,f)=(i+(-1)^e j, e+f)
def dihedral(n):
    # n=20 -> Z10 x Z2
    m=n//2
    def mul(a,b):
        i,e=a; j,f=b
        return ((i + (j if e==0 else -j))%m, (e+f)%2)
    elems=[(i,e) for e in range(2) for i in range(m)]
    return group_table(mul,elems)

L=dihedral(20)
print(is_latin(L), score(L))
