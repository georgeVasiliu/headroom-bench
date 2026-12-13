P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
S=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
N=47
best=[]
for m in range(2,15):
  for a in range(m):
    for b in range(m):
      if a==0 and b==0: continue
      # counts per orientation
      vecs=set()
      for s in S:
        v=[0]*m
        for (x,y) in s: v[(a*x+b*y)%m]+=1
        vecs.add(tuple(v))
      if len(vecs)!=1: continue
      v=list(vecs)[0]
      T=[0]*m
      for x in range(N):
        for y in range(N): T[(a*x+b*y)%m]+=1
      ub=min(T[c]//v[c] for c in range(m) if v[c]>0)
      best.append((ub,m,a,b,v,T))
best.sort(reverse=True)
for t in best[:10]: print(t)
