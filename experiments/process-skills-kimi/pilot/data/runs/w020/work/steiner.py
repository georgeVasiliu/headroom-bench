from itertools import combinations

def cyclic_sts(v):
 # base blocks containing 0, canonical a<b, develop mod v; for v=6k+1
 pairs=[]
 for a,b in combinations(range(1,v),2):
  B=(0,a,b)
  dif=[(x-y)%v for x in B for y in B if x!=y]
  if len(set(dif))==6:pairs.append((B,set(dif)))
 out=[]
 def rec(start,chosen,cov):
  if len(cov)==v-1:
   out.append(chosen[:]);return
  for k in range(start,len(pairs)):
   B,d=pairs[k]
   if not d&cov:rec(k+1,chosen+[B],cov|d)
 rec(0,[],set())
 return out

def blocks_cyclic(v,bases):
 T=[]
 for B in bases:
  for k in range(v):T.append(tuple((x+k)%v for x in B))
 return T

def loop_from_sts(v,T):
 n=v+1; third={}
 for B in T:
  for x,y in combinations(B,2):
   z=next(iter(set(B)-{x,y}));third[x,y]=third[y,x]=z
 L=[[0]*n for _ in range(n)] # use identity=v, points0..v-1, relabel identity 0 later irrelevant
 e=v
 for r in range(n):
  for c in range(n):
   if r==e:L[r][c]=c
   elif c==e:L[r][c]=r
   elif r==c:L[r][c]=e
   else:L[r][c]=third[r,c]
 return L

def inter(L):
 n=len(L);z=0;dist={}
 for r in range(n):
  for s in range(r+1,n):
   t=sum(L[r][c]==L[s][d] and L[r][d]==L[s][c] for c in range(n) for d in range(c+1,n))
   z+=t;dist[t]=dist.get(t,0)+1
 return z,dist

def pasch(T):
 S=set(frozenset(x) for x in T);p=0
 # every 2 intersecting triples etc just combinations for small
 for A,B in combinations(T,2):
  if len(set(A)&set(B))!=1:continue
  for C,D in combinations(T,2):
   pass
 # known: intercalates baseline formula gives P, skip
bases=cyclic_sts(19)
print('cyclic systems',len(bases),bases)
best=None
for bs in bases:
 T=blocks_cyclic(19,bs);L=loop_from_sts(19,T);res=inter(L)
 print(bs,res)
 if best is None or res[0]>best[0]:best=(res[0],L)
if best:
 with open('/work/steiner_candidate.txt','w') as f:
  for row in best[1]:f.write(' '.join(map(str,row))+'\n')
