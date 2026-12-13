import itertools,sys
N=int(sys.argv[1])
def score(L):
    c=0
    for r1 in range(N):
        for r2 in range(r1+1,N):
            pos=[0]*N
            for c2 in range(N): pos[L[r2][c2]]=c2
            for c1 in range(N):
                c2=pos[L[r1][c1]]
                if c2>c1 and L[r2][c1]==L[r1][c2]: c+=1
    return c
best=[-1,None];cnt=[0]
def rec(rows,usedcols):
    r=len(rows)
    if r==N:
        cnt[0]+=1
        s=score(rows)
        if s>best[0]: best[0]=s;best[1]=[row[:] for row in rows]
        return
    rest=[x for x in range(N) if x!=r]
    for perm in itertools.permutations(rest):
        row=[r]+list(perm)
        ok=True
        for c in range(N):
            if row[c] in usedcols[c]: ok=False;break
        if ok:
            for c in range(N): usedcols[c].add(row[c])
            rows.append(row)
            rec(rows,usedcols)
            rows.pop()
            for c in range(N): usedcols[c].discard(row[c])
for p in itertools.permutations([x for x in range(1,N)]):
    rows=[[0]+list(p)]
    usedcols=[set() for _ in range(N)]
    for c in range(N): usedcols[c].add(rows[0][c])
    rec(rows,usedcols)
print("num reduced",cnt[0],"max score",best[0])
for r in best[1]: print(r)
