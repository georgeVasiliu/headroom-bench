import sys
N=6
best=0; bestL=None
cnt=0
def count6(L):
    t=0
    for r1 in range(N):
        for r2 in range(r1+1,N):
            for c1 in range(N):
                for c2 in range(c1+1,N):
                    if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: t+=1
    return t
# enumerate reduced latin squares of order 6
L=[[0]*N for _ in range(N)]
def rec(r,c):
    global cnt,best,bestL
    if r==N:
        cnt+=1
        t=count6(L)
        if t>best: best=t; bestL=[row[:] for row in L]
        return
    if c==N:
        rec(r+1,1); return
    for v in range(N):
        if v in L[r][:c]: continue
        ok=True
        for rr in range(r):
            if L[rr][c]==v: ok=False;break
        if not ok: continue
        L[r][c]=v
        rec(r,c+1)
        L[r][c]=0
L[0]=list(range(N))
for i in range(N): L[i][0]=i
rec(1,1)
print("reduced count",cnt,"best",best)
for row in bestL: print(row)
