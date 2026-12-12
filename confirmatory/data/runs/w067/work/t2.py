m=5
def th(a): return 1 if a in (0,1) else -1
def sym(i,a,j,b): return ((i+th(a)*j)%m, (a+b)%4)
n=20
L=[[0]*n for _ in range(n)]
for r in range(n):
    i,a=divmod(r,4)
    for c in range(n):
        j,b=divmod(c,4)
        s,cc=sym(i,a,j,b); L[r][c]=s*4+cc
from collections import Counter
cnt=Counter()
for r1 in range(n):
  for r2 in range(n):
    if r1==r2: continue
    for c1 in range(n):
      for c2 in range(n):
        if c1==c2: continue
        if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]:
            i,a=divmod(r1,4); i2,a2=divmod(r2,4); j,b=divmod(c1,4); j2,b2=divmod(c2,4)
            cnt[(a==a2,b==b2)]+=1
print(cnt)
