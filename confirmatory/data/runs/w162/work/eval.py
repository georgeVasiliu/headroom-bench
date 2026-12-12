import itertools, random, sys

def count(L,n):
    c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,n):
                    if a[c2]==y and b[c2]==x: c+=1
    return c

# enumerate reduced latin squares of order n
def reduced(n):
    L=[[0]*n for _ in range(n)]
    L[0]=list(range(n))
    for i in range(n): L[i][0]=i
    col=[set([L[i][0]]) for i in range(n)]
    row=[set(L[i]) for i in range(n)]
    res=[]
    def rec(i,j):
        if i==n:
            res.append([r[:] for r in L]); return
        if j==n:
            rec(i+1,1); return
        for v in range(n):
            if v in row[i] or v in col[j]: continue
            L[i][j]=v; row[i].add(v); col[j].add(v)
            rec(i,j+1)
            row[i].discard(v); col[j].discard(v)
    rec(1,1)
    return res

for n in (5,6):
    rs=reduced(n)
    best=max(count(L,n) for L in rs)
    print(n,len(rs),"max",best)
