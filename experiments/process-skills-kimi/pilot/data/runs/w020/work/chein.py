# G=D10, Chein double order20

def gm(x,y):
 i=x%5;a=x//5;j=y%5;b=y//5
 return (i+(j if a==0 else -j))%5+5*(a^b)
def gi(x):
 i=x%5;a=x//5
 return ((-i if a else i)%5)+5*a
G=list(range(10));L=[]
for r in range(20):
 row=[]
 for c in range(20):
  if r<10 and c<10:z=gm(r,c)
  elif r<10 and c>=10:
   y=c-10;z=10+gm(y,r)
  elif r>=10 and c<10:
   x=r-10;z=10+gm(x,gi(c))
  else:
   x=r-10;y=c-10;z=gm(gi(y),x)
  row.append(z)
 L.append(row)
def inter(L):
 n=len(L);z=0;dist={}
 for r in range(n):
  for s in range(r+1,n):
   t=sum(L[r][c]==L[s][d] and L[r][d]==L[s][c] for c in range(n) for d in range(c+1,n))
   z+=t;dist[t]=dist.get(t,0)+1
 return z,dist
print('latin',all(len(set(x))==20 for x in L),all(len({L[r][c] for r in range(20)})==20 for c in range(20)))
print(inter(L))
with open('/work/chein_candidate.txt','w') as f:
 for row in L:f.write(' '.join(map(str,row))+'\n')
