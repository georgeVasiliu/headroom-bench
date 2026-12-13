def inter(L):
    n=len(L); c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,n):
                    if a[c2]==y and b[c2]==x: c+=1
    return c
# Z2 x D10: elements (a,i,t)
els=[(a,i,t) for a in range(2) for t in range(2) for i in range(5)]
def mul(x,y):
    a,i,t=x; b,j,u=y
    return (a^b, (i + (j if t==0 else -j))%5, t^u)
L=[[els.index(mul(x,y)) for y in els] for x in els]
print("Z2xD10",inter(L))
open('s_g.txt','w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
# D20 : <r,s|r^10=s^2=1, srs=r^-1>
els2=[(i,t) for t in range(2) for i in range(10)]
def mul2(x,y):
    i,t=x; j,u=y
    return ((i + (j if t==0 else -j))%10, t^u)
L2=[[els2.index(mul2(x,y)) for y in els2] for x in els2]
print("D20",inter(L2))
