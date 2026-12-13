import sys
L=[[int(x) for x in l.split()] for l in open(sys.argv[1]) if l.strip()]
n=len(L); assert all(sorted(r)==list(range(n)) for r in L)
assert all(sorted(L[r][c] for r in range(n))==list(range(n)) for c in range(n))
cnt=0
for a in range(n):
 for b in range(a+1,n):
  p=[0]*n
  for c in range(n): p[L[a][c]]=L[b][c]
  cnt+=sum(1 for i in range(n) if p[i]>i and p[p[i]]==i)
print(n,cnt)
