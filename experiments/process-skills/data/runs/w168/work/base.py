import itertools, sys
N=20
def inter(L):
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
# Z2 x D10
def idx(a,i): return a*5+i
L=[[0]*20 for _ in range(20)]
for a in range(2):
  for i in range(5):
    for b in range(2):
      for j in range(5):
        # row (a,i) * col (b,j) = (i + (-1)^a j mod 5, a+b)
        s = ((i + (j if a==0 else -j))%5, (a+b)%2)
        L[idx(a,i)][idx(b,j)] = s[1]*5+s[0]
print("Z2xD10", inter(L))
open('s1300.txt','w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
# D20
def inter2(L): return inter(L)
L2=[[0]*20 for _ in range(20)]
for i in range(10):
  for j in range(10):
    L2[i][j]=(i+j)%10
  for j in range(10):
    L2[i][10+j]=(i-j)%10
for i in range(10):
  for j in range(10):
    L2[10+i][j]=(10-i+j)%10
    L2[10+i][10+j]=(10-i-j)%10
print("D20", inter(L2))
