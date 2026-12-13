import itertools, random
def count(L,n):
    I=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            pos={v:c for c,v in enumerate(b)}
            pi=[pos[a[c]] for c in range(n)]
            for c in range(n):
                if pi[pi[c]]==c and pi[c]>c: I+=1
    return I
# brute force order 5 via random search from Z5 variants
n=5
best=0; bestL=None
base=[[ (i+j)%5 for j in range(n)] for i in range(n)]
import random
random.seed(1)
for trial in range(20000):
    rows=[base[i][:] for i in range(n)]
    random.shuffle(rows)
    for r in range(n):
        perm=list(range(n)); random.shuffle(perm)
        rows[r]=[perm[x] for x in rows[r]]
    cols=list(range(n)); random.shuffle(cols)
    rows=[[row[c] for c in cols] for row in rows]
    v=count(rows,n)
    if v>best: best=v; bestL=rows
print("order5 best random isotopy of Z5:",best)
