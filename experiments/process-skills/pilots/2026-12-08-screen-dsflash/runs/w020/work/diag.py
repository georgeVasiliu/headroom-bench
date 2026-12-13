import sys, itertools, random
sys.path.insert(0,'.')
from verify import exact_det
M=[[int(x) for x in l.split()] for l in open('solution.txt') if l.strip()]
d=exact_det(M); print("det",d)
n=23
G=[[sum(M[i][k]*M[j][k] for k in range(n)) for j in range(n)] for i in range(n)]
from collections import Counter
c=Counter(abs(G[i][j]) for i in range(n) for j in range(n) if i!=j)
print("offdiag |G| dist:",sorted(c.items()))
print("diag:",set(G[i][i] for i in range(n)))
