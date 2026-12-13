import itertools, sys

N=20
def count(L):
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

# dihedral group of order 20: elements (i, s) i in Z10, s in {0,1}; (i,s)*(j,t)=(i+(-1)^s j, s+t)
def d20():
    el=[(i,s) for s in (0,1) for i in range(10)]
    idx={e:k for k,e in enumerate(el)}
    L=[]
    for (i,s) in el:
        row=[]
        for (j,t) in el:
            row.append(idx[((i+((-1)**s)*j)%10, s^t)])
        L.append(row)
    return L

# Z2 x D10 : D10 = dihedral order 10: (i,s) i in Z5
def d10():
    el=[(i,s) for s in (0,1) for i in range(5)]
    idx={e:k for k,e in enumerate(el)}
    L=[]
    for (i,s) in el:
        row=[]
        for (j,t) in el:
            row.append(idx[((i+((-1)**s)*j)%5, s^t)])
        L.append(row)
    return L

def direct(A,B):
    m=len(A); k=len(B)
    L=[]
    for r in range(m):
        for i in range(k):
            row=[]
            for c in range(m):
                for j in range(k):
                    row.append((A[r][c])*k+B[i][j])
            L.append(row)
    return L

def cyclic(n):
    return [[(r+c)%n for c in range(n)] for r in range(n)]

D20=d20(); D10=d10(); Z2=cyclic(2); Z5=cyclic(5); Z10=cyclic(10); Z4=[[(r+c)%4 for c in range(4)] for r in range(4)]
print("D20",count(D20))
print("D10",count(D10))
print("Z2xD10",count(direct(Z2,D10)))
print("Z4xD5",count(direct(Z4,Z5)))
print("Z10xZ2",count(direct(Z10,Z2)))
print("Z2xZ10",count(direct(Z2,Z10)))
print("Z2xZ2xZ5",count(direct(direct(Z2,Z2),Z5)))
