import sys
def cnt(L):
    n=len(L); c=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            for a in range(n):
                for b in range(a+1,n):
                    if L[r1][a]==L[r2][b] and L[r1][b]==L[r2][a]: c+=1
    return c
def load(f):
    return [[int(x) for x in l.split()] for l in open(f) if l.split()]
for f in sys.argv[1:]:
    L=load(f); n=len(L)
    ok=all(sorted(r)==list(range(n)) for r in L) and all(sorted(L[r][c] for r in range(n))==list(range(n)) for c in range(n))
    print(f, "latin" if ok else "NOTLATIN", cnt(L))
