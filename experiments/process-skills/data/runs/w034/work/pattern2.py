import json
exec(open('torus.py').read().split('for W in')[0])
r=solve(7,14,timeout=20)
sh=rots(P)
base=[]
for m in r:
    cells=set((i%7,i//7) for i in range(98) if m>>i&1)
    found=None
    for s in sh:
        w=max(x for x,y in s)+1;h=max(y for x,y in s)+1
        for oy in range(14):
            for ox in range(7):
                if set(((ox+x)%7,(oy+y)%14) for x,y in s)==cells:
                    found=[(ox+x,oy+y) for x,y in s];break
            if found:break
        if found:break
    assert found
    base.append(found)
N=47
best=(0,None)
for sx in range(7):
  for sy in range(14):
    placed=[]
    for k in range(-10,11):
      for l in range(-10,11):
        for pc in base:
          cells=[(x+sx+7*k,y+sy+14*l) for x,y in pc]
          if all(0<=x<N and 0<=y<N for x,y in cells):
            placed.append(cells)
    if len(placed)>best[0]: best=(len(placed),(sx,sy,placed))
print('best',best[0],best[1][:2])
placed=best[1][2]
cov=set()
for pc in placed: cov.update(pc)
print('covered',len(cov),'rem',N*N-len(cov))
json.dump(placed,open('pattern_valid.json','w'))
with open('solution.txt','w') as f:
    for pc in placed:
        f.write(' '.join(f'{x} {y}' for x,y in pc)+'\n')
