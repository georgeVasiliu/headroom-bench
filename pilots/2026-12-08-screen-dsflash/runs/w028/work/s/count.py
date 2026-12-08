N=23
trips=set()
deg=[0]*(N*N)
for x in range(N):
  for y in range(N):
    R=(x,y)
    for u in range(N):
      for v in range(N):
        if (u,v)==R: continue
        px,py=3*x-2*u,3*y-2*v
        if 0<=px<N and 0<=py<N:
          t=tuple(sorted([R,(u,v),(px,py)]))
          trips.add(t)
print(len(trips))
