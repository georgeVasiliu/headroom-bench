# D_20 = <r,s | r^10, s^2, srs=r^-1>, elements (a,e) with a in Z10, e in Z2
# order: index = 2*a+e ; group law (a,e)(b,d) = (a + (-1)^e b mod 10, e+d)
def idx(a,e): return 2*(a%10)+e
L=[[0]*20 for _ in range(20)]
for a in range(10):
    for e in range(2):
        r=idx(a,e)
        for b in range(10):
            for d in range(2):
                c=idx(b,d)
                aa=(a + (b if e==0 else -b))%10
                L[r][c]=idx(aa,(e+d)%2)
with open('solution.txt','w') as f:
    for row in L: f.write(' '.join(map(str,row))+'\n')
# count intercalates
import itertools
cnt=0
for r1 in range(20):
    for r2 in range(r1+1,20):
        for c1 in range(20):
            for c2 in range(c1+1,20):
                if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: cnt+=1
print("intercalates",cnt)
