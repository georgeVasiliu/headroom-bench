import itertools
n=5
def count_int(L):
    tot=0
    pos=[[0]*n for _ in range(n)]
    for r in range(n):
        for c in range(n): pos[r][L[r][c]]=c
    for a in range(n):
        for b in range(a+1,n):
            k=0
            for x in range(n):
                y=L[b][pos[a][x]]
                if y!=x and L[b][pos[a][y]]==x: k+=1
            tot+=k//2
    return tot
perms=list(itertools.permutations(range(n)))
res=[]
def bt(rows,used_cols_sets):
    if len(rows)==n:
        res.append([list(r) for r in rows]); return
    i=len(rows)
    for p in perms:
        if p[0]!=i: continue   # reduced: first column 0,1,2,3,4
        ok=True
        for c in range(n):
            if p[c] in used_cols_sets[c]: ok=False;break
        if not ok: continue
        rows.append(p)
        for c in range(n): used_cols_sets[c].add(p[c])
        bt(rows,used_cols_sets)
        for c in range(n): used_cols_sets[c].discard(p[c])
        rows.pop()
bt([tuple(range(n))],[set([0]),set([1]),set([2]),set([3]),set([4])])
print("reduced squares:",len(res))
best=0;hist={}
for L in res:
    k=count_int(L)
    hist[k]=hist.get(k,0)+1
    best=max(best,k)
print("max intercalates order5:",best)
print(sorted(hist.items()))
# save best
for L in res:
    if count_int(L)==best:
        open('o5best.txt','w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
        break
