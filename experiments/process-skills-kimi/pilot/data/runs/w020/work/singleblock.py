exec(open('/work/explore.py').read().split("Ls=reduced_latin(5)")[0])
Qs=reduced_latin(5)
pars=[tuple(map(int,z.split())) for z in open('/work/affine_best_pars.txt')]
base=[[int(x) for x in z.split()] for z in open('/work/solution.txt')]
best=(-1,None,None)
for bi,(A,B,C) in enumerate(pars):
 u,v=divmod(bi,4)
 for qi,Q in enumerate(Qs):
  if inter(Q)[0]==0:continue
  L=[x[:] for x in base]
  for k in range(5):
   for l in range(5):L[u*5+k][v*5+l]=5*(u^v)+(Q[A*k%5][B*l%5]+C)%5
  sc=inter(L)[0]
  if sc>best[0]:best=(sc,(bi,qi),L);print('best',sc,best[1])
print('final',best[:2])
if best[0]>1500:
 with open('/work/single_best.txt','w') as f:
  for row in best[2]:f.write(' '.join(map(str,row))+'\n')
