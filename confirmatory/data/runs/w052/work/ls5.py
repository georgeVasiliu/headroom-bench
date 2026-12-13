import itertools, sys
from collections import Counter

def perms_of(n):
    return list(itertools.permutations(range(n)))

def gen_reduced(n):
    # backtracking: row0 = 0..n-1, col0 = 0..n-1
    grid=[[None]*n for _ in range(n)]
    for c in range(n): grid[0][c]=c
    for r in range(n): grid[r][0]=r
    res=[]
    def rec(r,c):
        if r==n:
            res.append([row[:] for row in grid]); return
        if c==n:
            rec(r+1,1); return
        used_row=set(grid[r][:c])
        used_col=set(grid[i][c] for i in range(r))
        for v in range(n):
            if v in used_row or v in used_col: continue
            grid[r][c]=v
            rec(r,c+1)
            grid[r][c]=None
    rec(1,1)
    return res

n=5
squares=gen_reduced(n)
print("num reduced", len(squares))

def cycletype_weights(L,n):
    # for each row pair compute quotient permutation p_s^-1 p_r where p_r(x)= L[r][col of x in row0]
    # row0 = identity so p_r = L[r]
    types=[]
    for r1 in range(n):
        for r2 in range(r1+1,n):
            # sigma = p_r2^{-1} p_r1 ; as permutation on symbols: sigma(L[r1][c]) = L[r2][c]
            sigma=[0]*n
            for c in range(n):
                sigma[L[r1][c]]=L[r2][c]
            # cycle type
            seen=[False]*n; cycles=[]
            for x in range(n):
                if not seen[x]:
                    l=0; y=x
                    while not seen[y]:
                        seen[y]=True; y=sigma[y]; l+=1
                    cycles.append(l)
            c2=cycles.count(2); f=cycles.count(1)
            isinv = all(l<=2 for l in cycles)
            if isinv:
                w=64*c2+24*f
            else:
                w=16*c2
            types.append((tuple(sorted(cycles)),w,isinv))
    return types

best=None
cnt=Counter()
for L in squares:
    t=cycletype_weights(L,n)
    s=sum(w for _,w,_ in t)
    key=tuple(sorted(x[0] for x in t))
    cnt[key]=max(cnt[key],s)
    if best is None or s>best[0]: best=(s,L,t)
print("best outer weight sum:", best[0])
for row in best[1]: print(row)
for x in best[2]: print(x)
print("total with inner Z2^2:", 300+best[0])
print("distinct type-multisets:",len(cnt))
for k,v in sorted(cnt.items(), key=lambda kv:-kv[1])[:10]: print(v,k)
