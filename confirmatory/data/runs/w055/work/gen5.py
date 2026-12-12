def ic(L):
    n=len(L);c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                for c2 in range(c1+1,n):
                    if a[c1]==b[c2] and a[c2]==b[c1]: c+=1
    return c
def reduced(n):
    res=[];L=[[0]*n for _ in range(n)];L[0]=list(range(n))
    def bt(r,c,used):
        if r==n: res.append([x[:] for x in L]);return
        if c==n: bt(r+1,1,1);return
        for v in range(n):
            if used>>v&1: continue
            if v==0 and c==0: continue
            ok=all(L[rr][c]!=v for rr in range(r))
            if not ok: continue
            L[r][c]=v;bt(r,c+1,used|1<<v)
    bt(1,1,1)
    return res
R=reduced(5);print(len(R))
best=-1;bs=None
for L in R:
    v=ic(L)
    if v>best: best=v;bs=L
print("maxI5",best);print(bs)
# build product construction order 20: rows (i,p) i in 5, p in Z2^2 ; sym (s,t)
import itertools
def build(Q):
    n=20
    def rp(i,p): return i*4+p
    def sym(s,t): return s*4+t
    L=[[0]*20 for _ in range(20)]
    for i in range(5):
        for p in range(4):
            for j in range(5):
                for q in range(4):
                    L[rp(i,p)][j*4+q]=sym(Q[i][j], p^q)
    return L
L=build(bs);print("count",ic(L))
open('cand.txt','w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
