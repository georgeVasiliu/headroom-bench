import sys, itertools, random
def count(L,n=20):
    # count intercalates via tau: for each row pair, tau = sigma_s^{-1}sigma_r as perm on cols
    c=0
    for r in range(n):
        for s in range(r+1,n):
            # tau[c] = column where row s has symbol L[r][c]
            pos=[0]*n
            for cc in range(n): pos[L[s][cc]]=cc
            seen=[False]*n
            for cc in range(n):
                t=pos[L[r][cc]]
                if not seen[cc]:
                    seen[cc]=True; seen[t]=True
                    if t!=cc: c+=1
    return c
def check(L,n=20):
    for r in range(n):
        if sorted(L[r])!=list(range(n)): return False
    for c in range(n):
        if sorted(L[r][c] for r in range(n))!=list(range(n)): return False
    return True
# dihedral group of order 20: elements (i,e) i in Z10, e in Z2; (i,e)(j,f)=(i+(-1)^e j, e+f)
def dihedral():
    idx={}
    els=[(i,e) for e in range(2) for i in range(10)]
    idx={e:k for k,e in enumerate(els)}
    L=[[0]*20 for _ in range(20)]
    for a in els:
        for b in els:
            i,e=a; j,f=b
            p=( (i + (j if e==0 else -j))%10, (e+f)%2)
            L[idx[a]][idx[b]]=idx[p]
    return L
L=dihedral()
print(check(L), count(L))
def brute(L,n=20):
    c=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            for c1 in range(n):
                for c2 in range(c1+1,n):
                    if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: c+=1
    return c
print(brute(L))
