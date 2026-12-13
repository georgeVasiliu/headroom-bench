import itertools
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
def allred(n):
    perms=[p for p in itertools.permutations(range(n))]
    by0={r:[p for p in perms if p[0]==r] for r in range(n)}
    res=[];rows=[list(range(n))]
    cols=[{i} for i in range(n)]
    def bt(r):
        if r==n: res.append([x[:] for x in rows]);return
        for p in by0[r]:
            if all(p[c] not in cols[c] for c in range(n)):
                for c in range(n): cols[c].add(p[c])
                rows.append(list(p));bt(r+1);rows.pop()
                for c in range(n): cols[c].discard(p[c])
    bt(1)
    return res
for n in (4,5):
    R=allred(n)
    mx=max(ic(L) for L in R)
    print(n,len(R),"max",mx)
    if n==5:
        for L in R:
            if ic(L)==mx: print(L);break
