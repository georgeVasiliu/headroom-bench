import sys, itertools, random

N=20

def count(L):
    n=len(L); c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,n):
                    if a[c2]==y and b[c2]==x: c+=1
    return c

def count2(L):
    # via permutation 2-cycles
    n=len(L); tot=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            # tau: L[r1][c] -> L[r2][c]
            tau=[0]*n
            for c in range(n):
                tau[L[r1][c]]=L[r2][c]
            seen=[False]*n
            for x in range(n):
                if not seen[x] and tau[x]!=x:
                    y=x; ln=0
                    while not seen[y]:
                        seen[y]=True; y=tau[y]; ln+=1
                    if ln==2: tot+=1
    return tot

def check_latin(L):
    n=len(L)
    for r in L:
        if sorted(r)!=list(range(n)): return False
    for c in range(n):
        if sorted(L[r][c] for r in range(n))!=list(range(n)): return False
    return True

def show(L):
    return "\n".join(" ".join(str(x) for x in r) for r in L)
