import itertools, random
N=20
def count(L):
    n=len(L); t=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            p=[0]*n
            for c in range(n): p[L[r1][c]]=L[r2][c]
            for x in range(n):
                y=p[x]
                if y>x and p[y]==x: t+=1
    return t

def group_table(mult, elems):
    idx={e:i for i,e in enumerate(elems)}
    return [[idx[mult(a,b)] for b in elems] for a in elems]

# Z20
Z20=list(range(20))
print("Z20", count(group_table(lambda a,b:(a+b)%20, Z20)))
# Z10 x Z2
E=[(a,b) for a in range(10) for b in range(2)]
print("Z10xZ2", count(group_table(lambda x,y:((x[0]+y[0])%10,(x[1]+y[1])%2), E)))
# Z5xZ2xZ2
E=[(a,b,c) for a in range(5) for b in range(2) for c in range(2)]
print("Z5xZ2xZ2", count(group_table(lambda x,y:((x[0]+y[0])%5,(x[1]+y[1])%2,(x[2]+y[2])%2), E)))
# D20 dihedral order 20
E=[(i,j) for i in range(10) for j in range(2)]
def mult(x,y):
    i,j=x; k,l=y
    return ((i + (k if j==0 else -k))%10, (j+l)%2)
print("D20", count(group_table(mult,E)))
# D10 x Z2: D10 = order 10 = r^i s^j i in Z5, j in Z2
E=[(i,j,k) for i in range(5) for j in range(2) for k in range(2)]
def mult2(x,y):
    i,j,k=x; a,b,c=y
    return ((i + (a if j==0 else -a))%5, (j+b)%2, (k+c)%2)
print("D10xZ2", count(group_table(mult2,E)))
# Z5 semidirect Z4: elements r^i s^j, i in Z5, j in Z4, s r s^-1 = r^2 (2 has order 4 mod 5)
E=[(i,j) for i in range(5) for j in range(4)]
def mult3(x,y):
    i,j=x; k,l=y
    # s^j r^k s^-j = r^{2^j k}
    return ((i + pow(2,j,5)*k)%5, (j+l)%4)
print("Z5:Z4", count(group_table(mult3,E)))
