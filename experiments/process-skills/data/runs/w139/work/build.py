def count_inter(L,n):
    cnt=0
    pos=[[0]*n for _ in range(n)]
    for r in range(n):
        for c in range(n):
            pos[r][L[r][c]]=c
    for r1 in range(n):
        for r2 in range(r1+1,n):
            tau=[L[r2][pos[r1][z]] for z in range(n)]
            for z in range(n):
                w=tau[z]
                if w!=z and tau[w]==z: cnt+=1
    return cnt//2

def dihedral(m):
    # D_{2m}: elements (i,a) i in Z_m, a in Z_2 ; (i,a)*(j,b) = (i + (-1)^a j, a+b)
    n=2*m
    idx={(i,a):i*2+a for i in range(m) for a in range(2)}
    L=[[0]*n for _ in range(n)]
    for i in range(m):
        for a in range(2):
            for j in range(m):
                for b in range(2):
                    if a==0: k=(i+j)%m
                    else: k=(i-j)%m
                    L[idx[(i,a)]][idx[(j,b)]]=idx[(k,(a+b)%2)]
    return L

def prod(L1,n1,L2,n2):
    n=n1*n2
    L=[[0]*n for _ in range(n)]
    for i in range(n1):
        for a in range(n2):
            for j in range(n1):
                for b in range(n2):
                    L[i*n2+a][j*n2+b]=L1[i][j]*n2+L2[a][b]
    return L

D10=dihedral(5)
print("D10 intercalates:",count_inter(D10,10))
D20=dihedral(10)
print("D20 intercalates:",count_inter(D20,20))
P=prod(D10,10,[[0,1],[1,0]],2)
print("D10 x Z2 intercalates:",count_inter(P,20))
with open('prod_sol.txt','w') as f:
    for row in P: f.write(' '.join(map(str,row))+'\n')
