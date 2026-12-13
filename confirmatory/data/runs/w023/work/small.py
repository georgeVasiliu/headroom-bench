import itertools, sys

def count_inter(L,n):
    c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                for c2 in range(c1+1,n):
                    if a[c1]==b[c2] and a[c2]==b[c1]: c+=1
    return c

def enum_reduced(n):
    # reduced latin squares: first row 0..n-1, first col 0..n-1
    grid=[[-1]*n for _ in range(n)]
    grid[0]=list(range(n))
    for i in range(n): grid[i][0]=i
    rows=[{i} for i in range(n)]; rows[0]=set(range(n))
    cols=[set() for _ in range(n)]
    for j in range(n): cols[j].add(grid[0][j])
    for i in range(1,n): cols[0].add(grid[i][0])
    res=[]
    def rec(i,j):
        if i==n:
            res.append([row[:] for row in grid]); return
        if j==n:
            rec(i+1,1); return
        for v in range(n):
            if v in rows[i] or v in cols[j]: continue
            rows[i].add(v); cols[j].add(v); grid[i][j]=v
            rec(i,j+1)
            rows[i].discard(v); cols[j].discard(v)
    rec(1,1)
    return res

for n in [4,5,6]:
    R=enum_reduced(n)
    best=max(count_inter(L,n) for L in R)
    print(n, len(R), best, "bound", n*n*(n-1)//4, flush=True)
