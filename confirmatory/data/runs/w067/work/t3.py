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
            cnt[(a,a2)]+=1
print(sorted(cnt.items()))
# formula check for a=0,a2=2
for (a,a2) in [(0,2)]:
    tot=0
    for b in range(4):
        bp=(a+b+a2)%4
        for j in range(5):
            for jp in range(5):
                for ip in range(5):
                    i=(ip+th(a2)*jp-th(a)*j)%5
                    r1=i*4+a; r2=ip*4+a2; c1=j*4+b; c2=jp*4+bp
                    if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: tot+=1
    print("formula-impl",a,a2,tot)
