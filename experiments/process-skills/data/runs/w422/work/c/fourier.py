import cmath, itertools, math
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orient(c,t):
    out=[]
    for x,y in c:
        if t&4: x=-x
        for _ in range(t&3):
            x,y=y,-x
        out.append((x,y))
    return out
shapes=[orient(P,t) for t in range(8)]
best=[]
for p in range(2,15):
  for q in range(2,15):
    freqs=[]
    for a in range(p):
      for b in range(q):
        if a==0 and b==0: continue
        ok=True
        for sh in shapes:
          F=sum(cmath.exp(-2j*math.pi*(a*x/p+b*y/q)) for x,y in sh)
          if abs(F)>1e-9: ok=False;break
        if ok: freqs.append((a,b))
    if freqs: best.append((p,q,freqs))
for b in best[:20]: print(b)
