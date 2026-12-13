n=5
grid=[[-1]*n for _ in range(n)]
for j in range(n): grid[0][j]=j
for i in range(n): grid[i][0]=i
def inter(L):
    c=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            for a in range(n):
                for b in range(a+1,n):
                    if L[r1][a]==L[r2][b] and L[r1][b]==L[r2][a]: c+=1
    return c
res=[]
def rec(i,j,rowmask,cols):
    if i==n:
        res.append(inter(grid)); return
    if j==n:
        rec(i+1,1,1<<(i+1) if i+1<n else 0,cols); return
    for v in range(n):
        if not (rowmask>>v)&1 and not (cols[j]>>v)&1:
            grid[i][j]=v
            cols[j]|=1<<v
            rec(i,j+1,rowmask|1<<v,cols)
            cols[j]^=1<<v
rec(1,1,1<<1,[1<<j for j in range(n)])
from collections import Counter
print(sorted(Counter(res).items()), len(res))
