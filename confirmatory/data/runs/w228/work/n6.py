import sys
n=6
grid=[[-1]*n for _ in range(n)]
for j in range(n): grid[0][j]=j
for i in range(n): grid[i][0]=i
rowused=[0]*n; colused=[0]*n
for i in range(n):
    for j in range(n):
        if grid[i][j]>=0:
            rowused[i]|=1<<grid[i][j]; colused[j]|=1<<grid[i][j]
def inter(sq):
    tot=0
    for r in range(n):
        for s in range(r+1,n):
            pos=[0]*n
            for c in range(n): pos[sq[s][c]]=c
            for c in range(n):
                c2=pos[sq[r][c]]
                if c2!=c and pos[sq[r][c2]]==c: tot+=1
    return tot
best=[0,None]; cnt=0
cells=[(i,j) for i in range(1,n) for j in range(1,n)]
def rec(k):
    global cnt
    if k==len(cells):
        cnt+=1
        v=inter(grid)
        if v>best[0]:
            best[0]=v; best[1]=[row[:] for row in grid]
        return
    i,j=cells[k]
    for v in range(n):
        if not (rowused[i]>>v)&1 and not (colused[j]>>v)&1:
            grid[i][j]=v; rowused[i]|=1<<v; colused[j]|=1<<v
            rec(k+1)
            rowused[i]&=~(1<<v); colused[j]&=~(1<<v); grid[i][j]=-1
rec(0)
print("count",cnt,"best",best[0])
for row in best[1]: print(row)
