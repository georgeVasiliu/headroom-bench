import sys, itertools
# exhaustive max intercalates over reduced Latin squares of order n (n<=6)
def maxint(n):
    best=-1; bestL=None; cnt=[0]
    L=[[-1]*n for _ in range(n)]
    L[0]=list(range(n))
    for i in range(n): L[i][0]=i
    colused=[set([i]) for i in range(n)]
    rowused=[set([i]) for i in range(n)]
    rowused[0]=set(range(n))
    def intercalates(L):
        c=0
        for r1 in range(n):
            for r2 in range(r1+1,n):
                a=L[r1]; b=L[r2]
                posb={b[j]:j for j in range(n)}
                pi=[posb[a[j]] for j in range(n)]
                for j in range(n):
                    if pi[pi[j]]==j: c+=1
        return c//2
    def rec(r):
        nonlocal best,bestL
        if r==n:
            cnt[0]+=1
            v=intercalates(L)
            if v>best: best=v; bestL=[row[:] for row in L]
            return
        # choose permutation of remaining symbols for row r
        rem=[s for s in range(n) if s not in rowused[r]]
        for perm in itertools.permutations(rem):
            ok=True
            for j in range(1,n):
                if perm[j-1] in colused[j]: ok=False;break
            if not ok: continue
            L[r][1:]=perm
            for j in range(1,n): colused[j].add(perm[j-1])
            rec(r+1)
            for j in range(1,n): colused[j].discard(perm[j-1])
    rec(1)
    return best,bestL,cnt[0]

if __name__=='__main__':
    n=int(sys.argv[1])
    b,BL,c=maxint(n)
    print('n',n,'count',c,'max',b)
    for row in BL: print(' '.join(map(str,row)))
