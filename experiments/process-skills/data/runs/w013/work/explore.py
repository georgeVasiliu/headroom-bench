import itertools, random

def count(L):
    n=len(L); c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,n):
                    if a[c2]==y and b[c2]==x: c+=1
    return c

def z5():
    return [[(i+j)%5 for j in range(5)] for i in range(5)]
def zn(n):
    return [[(i+j)%n for j in range(n)] for i in range(n)]

def product(L1,L2):
    m=len(L1);k=len(L2)
    return [[ (L1[i//k][j//k], L2[i%k][j%k]) for j in range(m*k)] for i in range(m*k)]

def canon(L):
    # map tuples to ints
    vals=sorted(set(x for row in L for x in row))
    d={v:i for i,v in enumerate(vals)}
    return [[d[x] for x in row] for row in L]

L=canon(product(zn(2),zn(10)))
print("Z2 x Z10:",count(L))
L=canon(product(zn(4),zn(5)))
print("Z4 x Z5:",count(L))
L=canon(product(zn(2),product(zn(2),zn(5))))
print("Z2xZ2xZ5:",count(L))
print("Z5:",count(zn(5)))
print("Z10:",count(zn(10)))
print("Z20:",count(zn(20)))
