import itertools, sys

def count(L):
    n=len(L); c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            sig=[0]*n
            for k in range(n): sig[a[k]]=b[k]
            for x in range(n):
                if sig[x]>x and sig[sig[x]]==x: c+=1
    return c

def reduced(n):
    # rows: row0 = 0..n-1, first column 0..n-1
    res=[]
    L=[[0]*n for _ in range(n)]
    L[0]=list(range(n))
    colused=[set() for _ in range(n)]
    for c in range(n): colused[c].add(L[0][c])
    rowused=[set([L[0][c] for c in range(n)])]
    def bt(r):
        if r==n:
            res.append([row[:] for row in L]); return
        # row r must start with symbol r (first column reduced)
        rest=[s for s in range(n) if s!=r]
        for perm in itertools.permutations(rest):
            row=[r]+list(perm)
            ok=True
            for c in range(n):
                if row[c] in colused[c]: ok=False;break
            if not ok: continue
            L[r]=row
            for c in range(n): colused[c].add(row[c])
            bt(r+1)
            for c in range(n): colused[c].discard(row[c])
    bt(1)
    return res

for n in (4,5,6):
    rs=reduced(n)
    from collections import Counter
    cnt=Counter(count(L) for L in rs)
    print("n=",n,"num reduced",len(rs),"max",max(cnt),"dist",sorted(cnt.items()))
