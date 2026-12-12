import sys, itertools
from lib import count

def enum_reduced(n):
    # reduced: row0 = 0..n-1, col0 = 0..n-1
    grid=[[-1]*n for _ in range(n)]
    for j in range(n): grid[0][j]=j
    for i in range(n): grid[i][0]=i
    used=[[False]*n for _ in range(n)]  # used[r][sym]
    colused=[[False]*n for _ in range(n)]
    for j in range(n):
        used[0][j]=True; colused[j][j]=True
    best=[-1,None]
    def rec(i,j):
        if i==n:
            c=count(grid)
            if c>best[0]:
                best[0]=c; best[1]=[row[:] for row in grid]
            return
        if j==n:
            rec(i+1,1); return
        for s in range(n):
            if not used[i][s] and not colused[j][s]:
                used[i][s]=True; colused[j][s]=True; grid[i][j]=s
                rec(i,j+1)
                used[i][s]=False; colused[j][s]=False
    rec(1,1)
    return best

if __name__=='__main__':
    for n in [int(a) for a in sys.argv[1:]]:
        b=enum_reduced(n)
        print(n,b[0])
        for r in b[1]: print(' '.join(map(str,r)))
