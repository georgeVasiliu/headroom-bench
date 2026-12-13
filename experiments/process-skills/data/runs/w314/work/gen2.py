P=[[(x+y)%5 for y in range(5)] for x in range(5)]
Q=[[(x-y)%5 for y in range(5)] for x in range(5)]
ch=[P,Q,P,Q]
L=[[0]*20 for _ in range(20)]
for i in range(4):
    for x in range(5):
        for j in range(4):
            for y in range(5):
                L[i*5+x][j*5+y]=((i^j)*5+ch[i][x][y])
def paircount(r1,r2):
    c=0
    for c1 in range(20):
        for c2 in range(c1+1,20):
            if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: c+=1
    return c
tot=0
import collections
hist=collections.Counter()
for r1 in range(20):
    for r2 in range(r1+1,20):
        k=paircount(r1,r2); tot+=k
        i1,x1=divmod(r1,5); i2,x2=divmod(r2,5)
        hist[(i1!=i2,k)]+=1
print("total",tot)
print(sorted(hist.items()))
