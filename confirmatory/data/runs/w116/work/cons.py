import itertools, sys
N=20
def count(L):
    n=len(L); c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            # pi: a[c] -> b[c]
            pi={a[j]:b[j] for j in range(n)}
            seen=set()
            for x in range(n):
                if x in seen: continue
                # find cycle
                y=x; cyc=[]
                while y not in seen:
                    seen.add(y); cyc.append(y); y=pi[y]
                if len(cyc)==2: c+=1
    return c
def grp_table(elems, op):
    n=len(elems); idx={e:i for i,e in enumerate(elems)}
    return [[idx[op(elems[i],elems[j])] for j in range(n)] for i in range(n)]
# dihedral of order 20: (i,j) i in Z10, j in Z2 : composition (i,j)*(k,l) = (i+(-1)^j k, j+l)
D=[(i,j) for j in range(2) for i in range(10)]
def dop(x,y):
    i,j=x; k,l=y
    return ((i + (k if j==0 else -k))%10, (j+l)%2)
print("D10:", count(grp_table(D,dop)))
# Z2^2 x Z5
import numpy as np
E=[(a,b,c) for a in range(2) for b in range(2) for c in range(5)]
def eop(x,y): return ((x[0]+y[0])%2,(x[1]+y[1])%2,(x[2]+y[2])%5)
print("Z2^2xZ5:", count(grp_table(E,eop)))
# Z2 x Z10
F=[(a,b) for a in range(2) for b in range(10)]
def fop(x,y): return ((x[0]+y[0])%2,(x[1]+y[1])%10)
print("Z2xZ10:", count(grp_table(F,fop)))
