from itertools import product

def inter(L):
 n=len(L);z=0;dist={}
 for r in range(n):
  for s in range(r+1,n):
   t=sum(L[r][c]==L[s][d] and L[r][d]==L[s][c] for c in range(n) for d in range(c+1,n))
   z+=t;dist[t]=dist.get(t,0)+1
 return z,dist
pts=list(product(range(3),repeat=2));v=9;e=9
T=[]
for B in __import__('itertools').combinations(range(v),3):
 if all((sum(pts[x][k] for x in B)%3)==0 for k in range(2)):T.append(B)
third={}
for B in T:
 for x,y in __import__('itertools').combinations(B,2):third[x,y]=third[y,x]=next(iter(set(B)-{x,y}))
Q=[[0]*10 for _ in range(10)]
for r in range(10):
 for c in range(10):
  Q[r][c]=c if r==e else r if c==e else e if r==c else third[r,c]
print('STS blocks',T,'Q score',inter(Q))
# direct product macro C2, internal Q, symbols macro-major
L=[]
for a in range(2):
 for i in range(10):
  row=[]
  for b in range(2):
   for j in range(10):row.append(10*(a^b)+Q[i][j])
  L.append(row)
print('double',inter(L))
with open('/work/double_candidate.txt','w') as f:
 for row in L:f.write(' '.join(map(str,row))+'\n')
with open('/work/q10.txt','w') as f:
 for row in Q:f.write(' '.join(map(str,row))+'\n')
