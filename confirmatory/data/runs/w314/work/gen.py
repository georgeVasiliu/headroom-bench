import itertools, sys
def count(L,n=20):
    c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,n):
                    if a[c2]==y and b[c2]==x: c+=1
    return c
P=[[(x+y)%5 for y in range(5)] for x in range(5)]
Q=[[(x-y)%5 for y in range(5)] for x in range(5)]
def build(choice):
    L=[[0]*20 for _ in range(20)]
    for i in range(4):
        for x in range(5):
            for j in range(4):
                for y in range(5):
                    A=choice[i]
                    L[i*5+x][j*5+y]=((i^j)*5+A[x][y])
    return L
for ch in [[P,P,P,P],[P,Q,P,Q],[P,P,P,Q],[Q,Q,Q,Q]]:
    L=build(ch)
    ok=all(sorted(r)==list(range(20)) for r in L) and all(sorted(L[r][c] for r in range(20))==list(range(20)) for c in range(20))
    print([ 'P' if c is P else 'Q' for c in ch], 'latin',ok,'count',count(L))
