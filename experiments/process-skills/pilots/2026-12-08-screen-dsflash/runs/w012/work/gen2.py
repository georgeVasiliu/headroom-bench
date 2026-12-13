import itertools, random
f=[1, 2, 4, 8, 16, 32, 27, 17, 34, 31, 25, 13, 26, 15, 30, 23, 9, 18, 36, 35, 33, 29, 21, 5, 10, 20, 3, 6, 12, 24, 11, 22, 7, 14, 28, 19]
n=len(f)
def score(perm):
    s=set()
    for i in range(len(perm)):
        for j in range(i+1,len(perm)):
            s.add((j-i,perm[j]-perm[i]))
    return len(s)
best=(0,None)
k=0
for delrows in itertools.combinations(range(n),3):
    dr=set(delrows)
    rows=[i for i in range(n) if i not in dr]
    vals=[f[i] for i in rows]
    vs=sorted(vals)
    rank={v:r+1 for r,v in enumerate(vs)}
    perm=[rank[v] for v in vals]
    sc=score(perm)
    if sc>best[0]:
        best=(sc,perm,delrows)
        print("new best", sc, delrows)
    k+=1
    if sc==528: break
print("BEST", best)
