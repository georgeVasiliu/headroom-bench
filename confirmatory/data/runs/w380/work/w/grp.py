import itertools
N=20
def score(L):
    cnt=0
    for r1 in range(N):
        a=L[r1]
        for r2 in range(r1+1,N):
            b=L[r2]
            for c1 in range(N):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,N):
                    if a[c2]==y and b[c2]==x: cnt+=1
    return cnt
# dihedral: (a,b) a in Z10, b in Z2 ; e=2a+b
def mul(u,v):
    a,b=divmod(u,2); c,d=divmod(v,2)
    return 2*((a + (c if b==0 else (-c)%10))%10) + (b+d)%2
L=[[mul(i,j) for j in range(N)] for i in range(N)]
print("D20",score(L))
# Z20
L2=[[(i+j)%20 for j in range(20)] for i in range(20)]
print("Z20",score(L2))
# Z2 x Z10: e = a*10+b? use (a in Z2, b in Z10) -> a*10+b
def mul2(u,v):
    a,b=divmod(u,10); c,d=divmod(v,10)
    return ((a+c)%2)*10 + (b+d)%10
L3=[[mul2(i,j) for j in range(20)] for i in range(20)]
print("Z2xZ10",score(L3))
# Frobenius Z5:Z4
def mul3(u,v):
    a,b=divmod(u,4); c,d=divmod(v,4)   # a in Z5, b in Z4, action b: c-> 2^b c mod5
    return ((a + pow(2,b,5)*c)%5)*4 + (b+d)%4
L4=[[mul3(i,j) for j in range(20)] for i in range(20)]
print("Z5:Z4",score(L4))
open('/work/w/d20.txt','w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
