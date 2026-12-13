import itertools, sys

def intercalates(L):
    n=len(L); cnt=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,n):
                    if a[c2]==y and b[c2]==x: cnt+=1
    return cnt

# enumerate reduced latin squares of order 5 by backtracking row by row
n=5
res=[]
def rec(rows, usedcols):
    if len(rows)==n:
        res.append([r[:] for r in rows]); return
    i=len(rows)
    # row must be a permutation, first row 0..n-1, first column = row index (reduced)
    for perm in itertools.permutations(range(n)):
        if i==0:
            if perm!=tuple(range(n)): continue
        else:
            if perm[0]!=i: continue
        ok=True
        for j in range(n):
            if perm[j] in usedcols[j]: ok=False;break
        if not ok: continue
        for j in range(n): usedcols[j].add(perm[j])
        rows.append(list(perm))
        rec(rows,usedcols)
        rows.pop()
        for j in range(n): usedcols[j].discard(perm[j])
rec([], [set() for _ in range(n)])
print("num reduced order5:", len(res))
best=max(intercalates(L) for L in res)
from collections import Counter
print("M(5) =", best, Counter(intercalates(L) for L in res))
# save best
for L in res:
    if intercalates(L)==best:
        print(L); break
