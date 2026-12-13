def table_from_els(els, mul):
    idx={e:i for i,e in enumerate(els)}
    n=len(els)
    L=[[0]*n for _ in range(n)]
    for ai,a in enumerate(els):
        for bi,b in enumerate(els):
            L[ai][bi]=idx[mul(a,b)]
    return L
def write(L,path):
    with open(path,'w') as f:
        for row in L: f.write(' '.join(map(str,row))+'\n')
# D_10 order 20
els=[(i,j) for i in range(10) for j in range(2)]
def mulD(u,v):
    i,j=u;k,l=v
    return ((i + (k if j==0 else -k))%10, (j+l)%2)
write(table_from_els(els,mulD),'D20.txt')
# Q20
def mulQ(u,v):
    i,j=u;k,l=v
    s=(i+(k if j==0 else -k))%10; t=j+l
    if t>=2: t-=2; s=(s+5)%10
    return (s,t)
write(table_from_els(els,mulQ),'Q20.txt')
# F20 = Z5 : Z4
els2=[(i,j) for i in range(5) for j in range(4)]
def mulF(u,v):
    i,j=u;k,l=v
    return ((i+pow(2,j,5)*k)%5,(j+l)%4)
write(table_from_els(els2,mulF),'F20.txt')
# Z20, Z2xZ10, Z2^2xZ5
write([[(i+j)%20 for j in range(20)] for i in range(20)],'Z20.txt')
els3=[(i,j) for i in range(2) for j in range(10)]
write(table_from_els(els3,lambda u,v:((u[0]+v[0])%2,(u[1]+v[1])%10)),'Z2xZ10.txt')
els4=[(i,j,k) for i in range(2) for j in range(2) for k in range(5)]
write(table_from_els(els4,lambda u,v:((u[0]+v[0])%2,(u[1]+v[1])%2,(u[2]+v[2])%5)),'Z22xZ5.txt')
# D10 x Z2 (= D20) verify
els5=[(i,j,k) for i in range(10) for j in range(2) for k in range(2)]
def mul5(u,v):
    a=mulD((u[0],u[1]),v[:2])
    return (a[0],a[1],(u[2]+v[2])%2)
write(table_from_els(els5,mul5),'D10xZ2.txt')
