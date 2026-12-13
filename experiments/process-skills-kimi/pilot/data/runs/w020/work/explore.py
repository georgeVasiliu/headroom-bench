from itertools import permutations

def inter(L):
 n=len(L); z=0; pairs=[]
 for r in range(n):
  for s in range(r+1,n):
   t=0
   for c in range(n):
    for d in range(c+1,n):
     if L[r][c]==L[s][d] and L[r][d]==L[s][c]: t+=1
   if t:pairs.append((r,s,t))
   z+=t
 return z,pairs

def reduced_latin(n):
 L=[[-1]*n for _ in range(n)]
 for i in range(n):L[0][i]=L[i][0]=i
 out=[]
 def rec(k):
  if k==n*n:
   out.append([x[:] for x in L]);return
  r,c=divmod(k,n)
  if L[r][c]>=0:rec(k+1);return
  for x in range(n):
   if all(L[r][j]!=x for j in range(n)) and all(L[i][c]!=x for i in range(n)):
    L[r][c]=x;rec(k+1);L[r][c]=-1
 rec(n+1)
 return out
Ls=reduced_latin(5)
print('count',len(Ls))
b=[]
for L in Ls:
 sc,pa=inter(L);b.append((sc,L,pa))
b.sort(key=lambda x:-x[0])
from collections import Counter
print(Counter(x[0] for x in b))
for sc,L,pa in b[:5]:
 print('score',sc,'pairs',pa)
 for x in L:print(x)
# product V4 and best A
A=b[0][1]
V=[[i^j for j in range(4)] for i in range(4)]
# A macro, V internal
L=[]
for i in range(5):
 for a in range(4):
  row=[]
  for j in range(5):
   for c in range(4): row.append(4*A[i][j]+V[a][c])
  L.append(row)
print('product',inter(L)[0])
with open('/work/solution.txt','w') as f:
 for row in L:f.write(' '.join(map(str,row))+'\n')
