import itertools
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set()
cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
print(len(shapes))
N=47
best=[]
for p in range(2,9):
  for q in range(2,9):
    # coloring by (x mod p, y mod q)
    # count board cells per class
    B={}
    for x in range(N):
      for y in range(N):
        B[(x%p,y%q)]=B.get((x%p,y%q),0)+1
    # for each class, max coverage over placements
    M={}
    for (cx,cy) in B:
      m=0
      for s in shapes:
        for dx in range(-3,4):
          for dy in range(-4,5):
            c=sum(1 for (a,b) in s if (a+dx)%p==cx and (b+dy)%q==cy)
            m=max(m,c)
      M[(cx,cy)]=m
    ub=min(B[k]//M[k] for k in B if M[k]>0)
    best.append((ub,p,q))
best.sort()
print(best[:10])
