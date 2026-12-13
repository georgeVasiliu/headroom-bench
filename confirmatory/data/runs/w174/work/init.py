import sys
W=H=47
pls=[]
for line in open('pat7x14.txt'):
    v=list(map(int,line.split()))
    pls.append([(v[2*i],v[2*i+1]) for i in range(7)])
best=None
for sx in range(7):
  for sy in range(14):
    occ=set(); pieces=[]
    for px in range(-1,8):
      for py in range(-1,4):
        for p in pls:
            q=[(x+7*px+sx, y+14*py+sy) for x,y in p]
            if all(0<=x<W and 0<=y<H for x,y in q):
                if any(c in occ for c in q): continue
                for c in q: occ.add(c)
                pieces.append(q)
    holes=W*H-len(pieces)*7
    print(sx,sy,len(pieces),holes)
    if best is None or holes<best[0]: best=(holes,pieces)
print("BEST holes",best[0],"pieces",len(best[1]))
with open('initial.txt','w') as f:
    for q in best[1]:
        f.write(' '.join('%d %d'%c for c in q)+'\n')
