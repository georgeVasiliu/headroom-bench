import sys
sys.path.insert(0,'/work/c')
from lib import z, I_of
M=z(2); K=z(10); k=10
L=[[M[i//k][j//k]*k+K[i%k][j%k] for j in range(20)] for i in range(20)]
print('I(M)',I_of(M),'I(K)',I_of(K))
n=0
for r1 in range(20):
    for r2 in range(r1+1,20):
        for c1 in range(20):
            for c2 in range(c1+1,20):
                if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]:
                    a,x=divmod(r1,k); a2,x2=divmod(r2,k)
                    b,y=divmod(c1,k); b2,y2=divmod(c2,k)
                    if a!=a2 and x!=x2 and b!=b2 and y!=y2:
                        if n<5: print(r1,r2,c1,c2,'|',(a,x),(a2,x2),(b,y),(b2,y2),'Mab',M[a][b],M[a2][b2],M[a][b2],M[a2][b])
                        n+=1
print('total',n)
