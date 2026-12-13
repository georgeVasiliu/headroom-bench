import random, itertools
N=20
def count(L):
    n=len(L); tot=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]; perm=[0]*n
            for c in range(n): perm[a[c]]=b[c]
            k=0
            for s in range(n):
                t=perm[s]
                if t!=s and perm[t]==s and s<t: k+=1
            tot+=k
    return tot
def from_perms(perms):
    # rows = perms (each a permutation list), cols = points
    return [list(p) for p in perms]
def check(L):
    n=len(L)
    for r in L:
        assert sorted(r)==list(range(n))
    for c in range(n):
        assert sorted(L[r][c] for r in range(n))==list(range(n))
# 1-factorization based set T on Z_19 u {inf=19}
m=19
def iota(d):
    p=[0]*20
    for x in range(19):
        if x==d: p[x]=19
        else: p[x]=(2*d-x)%19
    p[19]=d
    return p
T=[list(range(20))]+[iota(d) for d in range(19)]
L=from_perms(T); check(L)
print("1factorization std:", count(L))
# also try other 1-factorizations: random ones from "starter" variations
