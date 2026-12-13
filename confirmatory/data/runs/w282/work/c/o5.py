import sys, itertools
sys.path.insert(0,'/work/c')
from lib import I_of
def reduced_ls(n):
    L=[[-1]*n for _ in range(n)]
    L[0]=list(range(n))
    for i in range(1,n): L[i][0]=i
    res=[]
    def bt(pos):
        if pos==n*n:
            res.append([row[:] for row in L]); return
        r,c=divmod(pos,n)
        if r==0 or c==0:
            bt(pos+1); return
        for v in range(n):
            if v in L[r]: continue
            if any(L[rr][c]==v for rr in range(r)): continue
            L[r][c]=v; bt(pos+1); L[r][c]=-1
    bt(0)
    return res
R=reduced_ls(5)
print('num reduced order5',len(R))
vals=sorted(set(I_of(L) for L in R))
print('I values',vals)
