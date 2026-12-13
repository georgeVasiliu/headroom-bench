import sys,collections
L=[list(map(int,l.split())) for l in open(sys.argv[1]) if l.strip()]
n=20
ks=collections.Counter()
tot=0
for i in range(n):
    pos={L[i][c]:c for c in range(n)}
    for j in range(i+1,n):
        k=sum(1 for c in range(n) if L[i][c]<L[j][c] and L[j][pos[L[j][c]]]==L[i][c])
        ks[k]+=1; tot+=k
print(tot, sorted(ks.items()))
# per row totals
rt=[0]*n
for i in range(n):
    pos={L[i][c]:c for c in range(n)}
    for j in range(n):
        if i==j: continue
        k=sum(1 for c in range(n) if L[i][c]<L[j][c] and L[j][pos[L[j][c]]]==L[i][c])
        rt[i]+=k
print(sorted(rt))
