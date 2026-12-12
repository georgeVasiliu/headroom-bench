def dihedral(n):  # n=2m
    m=n//2
    # elements (i,j) i in Zm, j in Z2 ; (i,j)*(i2,j2) = (i + (i2 if j==0 else -i2))%m, j^j2
    elems=[(i,j) for i in range(m) for j in range(2)]
    idx={e:k for k,e in enumerate(elems)}
    L=[]
    for (i,j) in elems:
        row=[]
        for (i2,j2) in elems:
            i3=(i + (i2 if j==0 else -i2))%m
            row.append(idx[(i3,j^j2)])
        L.append(row)
    return L

def count(L):
    n=len(L); tot=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            # relative perm sigma: column c -> column c' with L[r2][c']==L[r1][c]
            pos={L[r2][c]:c for c in range(n)}
            sig=[pos[L[r1][c]] for c in range(n)]
            k=sum(1 for c in range(n) if sig[sig[c]]==c and c<sig[c])
            tot+=k
    return tot
for n in [2,4,6,8,10,12,20]:
    print(n, count(dihedral(n)))
