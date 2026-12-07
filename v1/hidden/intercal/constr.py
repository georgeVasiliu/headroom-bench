import numpy as np, itertools, sys
sys.path.insert(0,'intercal'); from ls import count
# Fano Steiner quasigroup (idempotent)
lines=[(0,1,3),(1,2,4),(2,3,5),(3,4,6),(4,5,0),(5,6,1),(6,0,2)]
Q=[[0]*7 for _ in range(7)]
for i in range(7): Q[i][i]=i
for l in lines:
    for a,b,c in itertools.permutations(l): Q[a][b]=c
Q=np.array(Q)
def cnt_any(L):
    n=len(L); t=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            for c1 in range(n):
                for c2 in range(c1+1,n):
                    if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: t+=1
    return t
print('fano',cnt_any(Q))
P=np.zeros((14,14),int)
for a in range(2):
    for b in range(2):
        P[a*7:(a+1)*7,b*7:(b+1)*7]=Q+7*((a+b)%2)
print('Z2 x fano',cnt_any(P),count(P))
open('intercal/z2fano.txt','w').write('\n'.join(' '.join(map(str,r)) for r in P)+'\n')
Z=np.array([[(r+c)%7 for c in range(7)] for r in range(7)])
