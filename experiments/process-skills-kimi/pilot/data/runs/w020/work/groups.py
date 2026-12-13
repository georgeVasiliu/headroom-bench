N=20
# D_20 = <r,s | r^10=s^2=e, srs=r^-1>; elements r^i or r^i s

def mul(x,y):
 xi,xr=divmod(x,10) # wrong ordering helper unused

def elem(i,ref):return i+10*ref
def mult(x,y):
 i=x%10; a=x//10; j=y%10; b=y//10
 # r^i s^a * r^j s^b = r^(i+(-1)^a j) s^(a+b)
 return ((i+(j if a==0 else -j))%10)+10*(a^b)
L=[[mult(r,c) for c in range(N)] for r in range(N)]
with open('/work/solution.txt','w') as f:
 for row in L:f.write(' '.join(map(str,row))+'\n')

def inter(L):
 n=len(L);z=0; by={}
 for r in range(n):
  for s in range(r+1,n):
   t=sum(L[r][c]==L[s][d] and L[r][d]==L[s][c] for c in range(n) for d in range(c+1,n))
   z+=t;by[t]=by.get(t,0)+1
 return z,by
print(inter(L))
print('involutions',[x for x in range(N) if mult(x,x)==0])
