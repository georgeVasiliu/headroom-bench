import sys
def score(L):
    n=len(L); c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                for c2 in range(c1+1,n):
                    if a[c1]==b[c2] and a[c2]==b[c1]: c+=1
    return c
for f in sys.argv[1:]:
    L=[[int(x) for x in ln.split()] for ln in open(f) if ln.split()]
    n=len(L)
    ok = all(sorted(r)==list(range(n)) for r in L) and all(len(set(L[r][c] for r in range(n)))==n for c in range(n))
    print(f,"n=",n,"latin=",ok,"score=",score(L))
