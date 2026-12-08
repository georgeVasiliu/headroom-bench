from fast import score
import numpy as np
res=[]
for J in range(2,200):
    for M in range(J, 20000):
        A=[n for n in range(1,M+1) if (n//(n&-n))<=J]
        if len(A)==100:
            s,p=score(A)
            res.append((s+p,s,p,J,M,A[-1]))
res.sort()
for r in res[:25]: print(r[:6])
