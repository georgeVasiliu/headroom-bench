import sys
def load(p):
    L=[[int(x) for x in l.split()] for l in open(p) if l.strip()]
    return L
def chk(L):
    n=len(L)
    assert all(len(r)==n for r in L)
    assert all(sorted(r)==list(range(n)) for r in L)
    for c in range(n):
        assert sorted(L[r][c] for r in range(n))==list(range(n))
    cnt=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            for c1 in range(n):
                for c2 in range(c1+1,n):
                    if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: cnt+=1
    return cnt
L=load(sys.argv[1]); print("n",len(L),"latin_ok score",chk(L))
