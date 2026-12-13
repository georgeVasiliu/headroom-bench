def count(L):
    n=len(L); c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            sig=[0]*n
            for k in range(n): sig[a[k]]=b[k]
            for x in range(n):
                if sig[x]>x and sig[sig[x]]==x: c+=1
    return c

def dih(n):
    m=n//2; L=[[0]*n for _ in range(n)]
    for a in range(n):
        for b in range(n):
            if a<m:
                res=(a+b)%m if b<m else m+((a+b-m)%m)
            else:
                x=a-m
                res=m+((x-b)%m) if b<m else ((x-(b-m))%m)
            L[a][b]=res
    return L

def cyc(n): return [[(a+b)%n for b in range(n)] for a in range(n)]

def invrows(A):
    n=len(A)
    # B_r = A_r^{-1} o A_e   (as permutations on symbols)
    Ae=A[0]
    B=[]
    for r in range(n):
        Ar=A[r]
        inv=[0]*n
        for c in range(n): inv[Ar[c]]=c
        B.append([inv[Ae[c]] for c in range(n)])
    return B

def build(A,B,C,D):
    m=len(A); n=2*m
    L=[[0]*n for _ in range(n)]
    for r in range(m):
        for c in range(m):
            L[r][c]=A[r][c]
            L[r][m+c]=m+B[r][c]
            L[m+r][c]=m+C[r][c]
            L[m+r][m+c]=D[r][c]
    return L

def checklat(L):
    n=len(L)
    for r in range(n):
        if sorted(L[r])!=list(range(n)): return False
    for c in range(n):
        if sorted(L[r][c] for r in range(n))!=list(range(n)): return False
    return True

A=dih(10); B=invrows(A)
print("I(D10)=",count(A)," I(invrows D10)=",count(B))
L=build(A,B,B,A); print("latin",checklat(L),"total",count(L))
A2=cyc(10); B2=invrows(A2)
print("I(Z10)=",count(A2)," I(invrows Z10)=",count(B2))
L2=build(A2,B2,B2,A2); print("latin",checklat(L2),"total",count(L2))
