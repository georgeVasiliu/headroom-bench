import itertools, sys

def count_inter(L,n):
    # per row pair, count 2-cycles of tau: z -> L[r2][pos_r1[z]]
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
                if w!=z and tau[w]==z:
                    cnt+=1
    return cnt//2

n=5
squares=[]
L=[[-1]*n for _ in range(n)]
def bt(r,c):
    if r==n:
        squares.append([row[:] for row in L]); return
    if c==n:
        bt(r+1,0); return
    if r==0:
        L[r][c]=c; bt(r,c+1); return
    if c==0:
        L[r][0]=r; bt(r,1); return
    used=set(L[r][:c])|set(L[i][c] for i in range(r))
    for v in range(n):
        if v not in used:
            L[r][c]=v; bt(r,c+1)
bt(0,0)
print("num reduced order5:",len(squares))
best=0;bestL=None
from collections import Counter
cc=Counter()
for S in squares:
    v=count_inter(S,n)
    cc[v]+=1
    if v>best: best=v;bestL=S
print("counts histogram:",sorted(cc.items()))
print("best",best)
for row in bestL: print(row)
