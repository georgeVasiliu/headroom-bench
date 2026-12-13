N=20
# D_10 = Z_10 x| Z_2 : (a,b)*(c,d) = (a + (-1)^b c mod 10, b+d mod 2)
def mul(x,y):
    a,b=divmod(x,10); c,d=divmod(y,10)
    return ((a + (c if b==0 else -c))%10) + 10*((b+d)%2)
L=[[mul(r,c) for c in range(N)] for r in range(N)]
def count(L):
    n=len(L); cnt=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            # pi mapping
            inv=[0]*n
            for c in range(n): inv[b[c]]=a[c]
            seen=[False]*n
            for x in range(n):
                if not seen[x]:
                    y=inv[x]; l=1; seen[x]=True
                    while y!=x: seen[y]=True; y=inv[y]; l+=1
                    if l==2: cnt+=1
    return cnt
print(count(L))
open('sol_d10.txt','w').write('\n'.join(' '.join(map(str,row)) for row in L)+'\n')
