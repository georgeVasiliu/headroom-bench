def mul(x,y):
    e,k=x; e2,k2=y
    return ((e+e2)%2, (k + (k2 if e==0 else -k2))%10)
L=[[0]*20 for _ in range(20)]
for a in range(20):
    for b in range(20):
        e,k=mul((a//10,a%10),(b//10,b%10))
        L[a][b]=e*10+k
# check latin
assert all(sorted(r)==list(range(20)) for r in L)
assert all(sorted(L[r][c] for r in range(20))==list(range(20)) for c in range(20))
cnt=0
for r1 in range(20):
    for r2 in range(r1+1,20):
        for c1 in range(20):
            for c2 in range(c1+1,20):
                if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: cnt+=1
print("dihedral",cnt)
open('sol_d20.txt','w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
