import sys
def read(p):
    L=[[int(x) for x in line.split()] for line in open(p) if line.strip()]
    return L
def icount(L):
    n=len(L)
    pos=[[0]*n for _ in range(n)]
    for r in range(n):
        for c in range(n): pos[r][L[r][c]]=c
    tot=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            # 2-cycles of sigma
            seen=[False]*n; k=0
            for x in range(n):
                if not seen[x]:
                    y=L[r2][pos[r1][x]]
                    if y!=x and L[r2][pos[r1][y]]==x:
                        k+=1; seen[x]=seen[y]=True
                    else: seen[x]=True
            tot+=k
    return tot
def table(els,mul):
    idx={e:i for i,e in enumerate(els)}; n=len(els)
    return [[idx[mul(a,b)] for b in els] for a in els]
def write(L,p):
    open(p,'w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
# D5 order 10
e5=[(i,j) for i in range(5) for j in range(2)]
def mD5(u,v):
    i,j=u;k,l=v
    return ((i+(k if j==0 else -k))%5,(j+l)%2)
D5=table(e5,mD5)
write(D5,'D5.txt')
print('D5',icount(D5))
# D5 x Z2
e=[(i,j,k) for i in range(5) for j in range(2) for k in range(2)]
def m(u,v):
    a=mD5((u[0],u[1]),(v[0],v[1])); return (a[0],a[1],(u[2]+v[2])%2)
P=table(e,m); write(P,'D5xZ2.txt'); print('D5xZ2',icount(P))
D10=read('D20.txt'); print('D10dihedral(order20)',icount(D10))
# also Z5 x Z2 x Z2
e=[(i,j,k) for i in range(5) for j in range(2) for k in range(2)]
def m2(u,v): return ((u[0]+v[0])%5,(u[1]+v[1])%2,(u[2]+v[2])%2)
P2=table(e,m2); write(P2,'Z5xZ2xZ2.txt'); print('Z5xZ2xZ2',icount(P2))
