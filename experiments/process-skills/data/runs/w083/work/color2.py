P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells);my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set();cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur));SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)
N=47
found=[]
for m in range(2,13):
  for a in range(m):
    for b in range(m):
      if a==0 and b==0: continue
      ms=set(tuple(sorted(((a*c[0]+b*c[1])%m) for c in s)) for s in SH)
      if len(ms)==1:
        found.append((m,a,b,next(iter(ms))))
for f in found[:50]:
    m,a,b,ms=f
    bc=[0]*m
    for x in range(N):
      for y in range(N): bc[(a*x+b*y)%m]+=1
    print("m=%d a=%d b=%d piece=%s board=%s"%(m,a,b,ms,bc))
print(len(found))
