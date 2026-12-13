def dihedral(n):  # order n=2m
    m=n//2
    # elements (a,i): a in {0,1}, i in Z_m ; product (a,i)(b,j) = (a+b, ((-1)^b i + j) mod m)
    def mul(x,y):
        a,i=x; b,j=y
        return ((a+b)%2, ((1 if b==0 else -1)*i + j)%m)
    els=[(a,i) for a in range(2) for i in range(m)]
    L=[[0]*n for _ in range(n)]
    idx={e:k for k,e in enumerate(els)}
    for r,x in enumerate(els):
        for c,y in enumerate(els):
            L[r][c]=idx[mul(x,y)]
    return L
def count(L):
    n=len(L); tot=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            a=L[r1]; b=L[r2]
            pos={v:c for c,v in enumerate(b)}
            seen=[False]*n
            for c in range(n):
                if not seen[c]:
                    x=a[c]
                    c2=pos.get(x,None)
                    if c2 is None: continue
                    if a[c2]==b[c]:
                        seen[c]=True; seen[c2]=True; tot+=1
    return tot
L=dihedral(20)
print(count(L))
open('d20.txt','w').write('\n'.join(' '.join(map(str,row)) for row in L)+'\n')
