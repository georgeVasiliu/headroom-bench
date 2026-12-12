def dih(m):
    E=[(k,t) for t in (0,1) for k in range(m)]
    idx={e:i for i,e in enumerate(E)}
    def mul(a,b):
        k,t=a; p,u=b
        return ((k+p)%m,u) if t==0 else ((k-p)%m,1-u)
    return [[idx[mul(a,b)] for b in E] for a in E]
def prod(A,B):
    return [[ (A[i][j]*len(B)+B[a][b]) for j in range(len(A)) for b in range(len(B))] for i in range(len(A)) for a in range(len(B))]
def sc(L):
    n=len(L);c=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            pos=[0]*n
            for c2 in range(n): pos[L[r2][c2]]=c2
            for c1 in range(n):
                c2=pos[L[r1][c1]]
                if c2>c1 and L[r2][c1]==L[r1][c2]: c+=1
    return c
def w(name,L):
    open(name,'w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
    print(name,len(L),sc(L))
d10=dih(5); w('d10.txt',d10)
I2=[[0,1],[1,0]]
p=prod(I2,d10); w('p2x10.txt',p)
d20=dih(10); w('d20.txt',d20)
