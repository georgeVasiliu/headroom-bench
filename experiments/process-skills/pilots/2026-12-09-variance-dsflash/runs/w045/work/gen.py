import itertools, random

N=20
def count(L):
    n=len(L); tot=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            perm=[0]*n
            for c in range(n): perm[a[c]]=b[c]
            k=0
            for s in range(n):
                t=perm[s]
                if t!=s and perm[t]==s and s<t: k+=1
            tot+=k
    return tot

def from_group(mult, elems):
    n=len(elems)
    idx={e:i for i,e in enumerate(elems)}
    return [[idx[mult(elems[r],elems[c])] for c in range(n)] for r in range(n)]

# cyclic Z20
print("Z20", count(from_group(lambda a,b:(a+b)%20, list(range(20)))))
# Z2xZ10
E=[(a,b) for a in range(2) for b in range(10)]
print("Z2xZ10", count(from_group(lambda x,y:((x[0]+y[0])%2,(x[1]+y[1])%10), E)))
# Z4xZ5
E=[(a,b) for a in range(4) for b in range(5)]
print("Z4xZ5", count(from_group(lambda x,y:((x[0]+y[0])%4,(x[1]+y[1])%5), E)))
# Z2^2 x Z5
E=[(a,b,c) for a in range(2) for b in range(2) for c in range(5)]
print("Z2^2xZ5", count(from_group(lambda x,y:((x[0]+y[0])%2,(x[1]+y[1])%2,(x[2]+y[2])%5), E)))
# Dihedral of order 20: elements (i,eps), i in Z10, eps in Z2; (i,e)*(j,f) = (i+(-1)^e j, e+f)
E=[(i,e) for i in range(10) for e in range(2)]
def dmul(x,y):
    i,e=x; j,f=y
    return ((i + (j if e==0 else -j))%10, (e+f)%2)
print("D20", count(from_group(dmul, E)))
