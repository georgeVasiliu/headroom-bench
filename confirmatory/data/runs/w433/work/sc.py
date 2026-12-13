import sys
L=[list(map(int,l.split())) for l in open(sys.argv[1]) if l.strip()]
n=len(L)
c=0
for r1 in range(n):
  for r2 in range(r1+1,n):
    for c1 in range(n):
      for c2 in range(c1+1,n):
        if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1]: c+=1
print(n,c)
