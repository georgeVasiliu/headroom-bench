from lib import *
def Z2k(k):
    n=1<<k
    return [[i^j for j in range(n)] for i in range(n)]
print("Z2^3", count(Z2k(3)))
print("Z2^4", count(Z2k(4)))
# twist construction: M order m, k=2
def twist(M,k=2):
    m=len(M)
    # rows (i,a), cols (j,b), symbol (M[i][j], a^b)
    rows=[]
    for i in range(m):
        for a in range(k):
            rows.append([(M[i][j], a^b) for j in range(m) for b in range(k)])
    # encode as ints
    enc=[[x*k+y for (x,y) in r] for r in rows]
    return enc
M=Z2k(2)
print("twist(Z2^2,2)", count(twist(M)))
M=[[i for i in range(5)]]
