import sys
NX,NY,NZ=7,8,9
N=NX*NY*NZ
def idx(x,y,z): return x+NX*(y+NY*z)
adj=[[] for _ in range(N)]
for z in range(NZ):
  for y in range(NY):
    for x in range(NX):
      v=idx(x,y,z)
      for d in (1,-1):
        adj[v].append(idx((x+d)%NX,y,z))
        adj[v].append(idx(x,(y+d)%NY,z))
        adj[v].append(idx(x,y,(z+d)%NZ))
with open('adj.h','w') as f:
  f.write('int ADJ[%d][6]={\n'%N)
  for v in range(N):
    f.write('{%s},\n'%','.join(map(str,adj[v])))
  f.write('};\n')
  f.write('int XC[%d],YC[%d],ZC[%d];\n'%(N,N,N))
  for v in range(N):
    x=v%NX; y=(v//NX)%NY; z=v//(NX*NY)
    f.write('XC[%d]=%d;YC[%d]=%d;ZC[%d]=%d;\n'%(v,x,v,y,v,z))
