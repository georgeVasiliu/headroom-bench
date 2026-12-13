exec(open('/work/explore.py').read().split("Ls=reduced_latin(5)")[0])
Qs=reduced_latin(5)
pars=[tuple(map(int,z.split())) for z in open('/work/affine_best_pars.txt')]
best=(-1,None,None)
for qi,Q in enumerate(Qs):
 L=[]
 for u in range(4):
  for k in range(5):
   row=[]
   for v in range(4):
    A,B,C=pars[u*4+v]
    for l in range(5):row.append(5*(u^v)+(Q[A*k%5][B*l%5]+C)%5)
   L.append(row)
 sc=inter(L)[0]
 if sc>best[0]:best=(sc,qi,L);print('best',sc,'q',qi,'qscore',inter(Q)[0])
print('final',best[:2])
with open('/work/replaceq_best.txt','w') as f:
 for row in best[2]:f.write(' '.join(map(str,row))+'\n')
