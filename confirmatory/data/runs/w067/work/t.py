import itertools
m=5
def th(a): return 1 if a in (0,1) else -1   # a in 0..3 representing Z2^2
def sym(i,a,j,b):
    return (i+th(a)*j)%m, (a+b)%4
n=20
# index rows/cols 0..19 -> (i,a) = (x//4, x%4)
L=[[0]*n for _ in range(n)]
for r in range(n):
    i,a=divmod(r,4)
    for c in range(n):
        j,b=divmod(c,4)
        s,cc=sym(i,a,j,b)
        L[r][c]=s*4+cc
# latin check
ok=all(len(set(row))==n for row in L) and all(len(set(L[r][c] for r in range(n)))==n for c in range(n))
print("latin",ok)
cnt=0
for r1 in range(n):
    for r2 in range(r1+1,n):
        for c1 in range(n):
            for c2 in range(c1+1,n):
                if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]:
                    cnt+=1
print("intercalates",cnt)

# check a specific claimed intercalate: rows (4,00),(0,10) -> idx 4*4+0=16, 0*4+2=2 ; cols (0,00)=0,(1,10)=1*4+2=6
r1,r2,c1,c2=16,2,0,6
print(L[r1][c1],L[r2][c2],L[r1][c2],L[r2][c1])
# brute count ordered
import itertools
cnt2=0
for r1 in range(n):
 for r2 in range(n):
  if r1==r2: continue
  for c1 in range(n):
   for c2 in range(n):
    if c1==c2: continue
    if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: cnt2+=1
print("ordered",cnt2, cnt2//2)
