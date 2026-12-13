def count(L):
    n=len(L); c=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            for c1 in range(n):
                for c2 in range(c1+1,n):
                    if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: c+=1
    return c
def mul_d(n):  # dihedral of order 2n
    def f(a,b):
        k1,m1=a%n,a//n; k2,m2=b%n,b//n
        k=(k1-k2)%n if m1 else (k1+k2)%n
        return k+ n*((m1+m2)%2)
    return f
for n in (5,10):
    f=mul_d(n)
    L=[[f(i,j) for j in range(2*n)] for i in range(2*n)]
    print("dihedral order",2*n,"score",count(L))
# Z10 x Z2
def f(a,b):
    i1,t1=a//2,a%2; i2,t2=b//2,b%2
    return ((i1+i2)%10)*2+((t1+t2)%2)
L=[[f(i,j) for j in range(20)] for i in range(20)]
print("Z10xZ2",count(L))
# Z20
L=[[(i+j)%20 for j in range(20)] for i in range(20)]
print("Z20",count(L))
# Z2^4 (order 16)
L=[[i^j for j in range(16)] for i in range(16)]
print("Z2^4",count(L))
