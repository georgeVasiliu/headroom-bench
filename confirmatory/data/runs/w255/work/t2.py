import sys
def count(L,n):
    I=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            pos=[0]*n
            for c,v in enumerate(b): pos[v]=c
            pi=[pos[a[c]] for c in range(n)]
            for c in range(n):
                if pi[c]>c and pi[pi[c]]==c: I+=1
    return I
def enum(n):
    best=0;bestL=None;cnt=0
    L=[[-1]*n for _ in range(n)]
    colused=[set() for _ in range(n)]
    def rec(r,c):
        nonlocal best,bestL,cnt
        if r==n:
            cnt+=1
            v=count(L,n)
            if v>best or bestL is None: best=v;bestL=[row[:] for row in L]
            return
        if c==n:
            rec(r+1,0); return
        for s in range(n):
            if s in L[r][:c] or s in colused[c]: continue
            L[r][c]=s; colused[c].add(s)
            rec(r,c+1)
            colused[c].discard(s); L[r][c]=-1
    rec(0,0)
    return best,bestL,cnt
for n in [3,4,5]:
    b,bl,cnt=enum(n)
    print(n,"max intercalates",b,"num LS",cnt)
    for row in bl: print(' '.join(map(str,row)))
