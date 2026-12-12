import sys
sys.path.insert(0,'/work/c')
from lib import z
M=z(2); K=z(10)
m=2;k=10
L=[[M[i//k][j//k]*k+K[i%k][j%k] for j in range(20)] for i in range(20)]
from collections import Counter
cnt=Counter()
for r1 in range(20):
    for r2 in range(r1+1,20):
        for c1 in range(20):
            for c2 in range(c1+1,20):
                if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]:
                    a,x=divmod(r1,k); a2,x2=divmod(r2,k)
                    b,y=divmod(c1,k); b2,y2=divmod(c2,k)
                    cnt[(a==a2,x==x2,b==b2,y==y2)]+=1
print(cnt)
