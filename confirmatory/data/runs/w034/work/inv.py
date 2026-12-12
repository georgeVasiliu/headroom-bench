import cmath,math
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def rots(c):
    out=set(); cur=list(c)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        out.add(norm(cur)); out.add(norm([(-x,y) for x,y in cur]))
    return out
sh=sorted(rots(P))
# Search periods m,n and frequencies a in 0..m-1,b 0..n-1 where all orientation transforms ~0
for m in range(1,25):
  for n in range(1,25):
    if m*n>300: continue
    good=[]
    for a in range(m):
      for b in range(n):
        if a==0 and b==0: continue
        ok=True
        for s in sh:
            z=sum(cmath.exp(2j*math.pi*(a*x/m+b*y/n)) for x,y in s)
            if abs(z)>1e-6: ok=False;break
        if ok: good.append((a,b))
    if good:
      print('period',m,n,'good',good[:20], 'count',len(good))
