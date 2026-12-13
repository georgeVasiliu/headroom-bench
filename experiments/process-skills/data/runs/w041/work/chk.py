N=20
def cnt(L):
    tot=0
    for r1 in range(N):
        for r2 in range(r1+1,N):
            for c1 in range(N):
                for c2 in range(c1+1,N):
                    if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: tot+=1
    return tot
# D_10 : (k,j) -> k*2+j, product (a,b)*(c,d) = (a + (-1)^b c mod 10, b+d mod 2)
def mul(x,y):
    a,b=divmod(x,2); c,d=divmod(y,2)
    return ((a + (c if b==0 else (-c)%10))%10)*2 + (b+d)%2
L=[[mul(x,y) for y in range(N)] for x in range(N)]
print("D10", cnt(L))
def mul2(x,y):
    a,b=divmod(x,2); c,d=divmod(y,2)
    return ((a+c)%10)*2 + (b+d)%2
L2=[[mul2(x,y) for y in range(N)] for x in range(N)]
print("Z2xZ10", cnt(L2))
