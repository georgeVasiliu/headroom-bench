import itertools, sys
M=[l.split() for l in open('best.txt') if l.strip()]
M=[[int(x) for x in r] for r in M]
n=len(M)
G=[[sum(M[i][k]*M[j][k] for k in range(n)) for j in range(n)] for i in range(n)]
from collections import Counter
c=Counter(G[i][j] for i in range(n) for j in range(n) if i!=j)
print("inner product histogram (ordered pairs):",sorted(c.items()))
print("row sums:",[sum(r) for r in M])
print("col sums:",[sum(M[i][j] for i in range(n)) for j in range(n)])
