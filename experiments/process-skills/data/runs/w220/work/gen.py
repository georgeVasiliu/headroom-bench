def score(L):
    n=len(L); tot=0
    for i in range(n):
        for j in range(i+1,n):
            posj=[0]*n
            for c in range(n): posj[L[j][c]]=c
            sig=[posj[L[i][c]] for c in range(n)]
            tot+=sum(1 for c in range(n) if sig[c]!=c and sig[sig[c]]==c)//2
    return tot
def dihedral(m):
    n=2*m
    def mul(x,y):
        e,a = divmod(x,m); f,b = divmod(y,m)
        return (a + (-b if e else b))%m + m*(e^f)
    return [[mul(x,y) for y in range(n)] for x in range(n)]
def inflate(L2):
    m=len(L2); n=2*m
    return [[ L2[i//2][j//2]*2 + ((i%2)+(j%2))%2 for j in range(n)] for i in range(n)]
def write(L,name):
    open(name,'w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
D20=dihedral(10); print('D20',score(D20))
D10=dihedral(5); print('D10',score(D10))
I=inflate(D10); print('inflate D10',score(I))
I2=inflate(dihedral(5)); print('inflate D10b',score(I2))
write(D20,'d20.txt')
