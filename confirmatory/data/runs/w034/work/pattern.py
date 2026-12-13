import json
exec(open('torus.py').read().split('for W in')[0])
r=solve(7,14,timeout=20)
base=[]
for m in r:
    cells=[(i%7,i//7) for i in range(98) if m>>i&1]
    base.append(cells)
N=47
best=(0,None)
# shift pattern by sx,sy mod periods
for sx in range(7):
  for sy in range(14):
    placed=[]
    # repeat k in -10..10, l
    for k in range(-10,11):
      for l in range(-10,11):
        for pc in base:
          cells=[(x+sx+7*k, y+sy+14*l) for x,y in pc]
          if all(0<=x<N and 0<=y<N for x,y in cells):
            placed.append(cells)
    if len(placed)>best[0]:
        best=(len(placed),(sx,sy,placed))
print('best pieces',best[0],'shift',best[1][:2])
placed=best[1][2]
cov=set()
for pc in placed: cov.update(pc)
print('covered',len(cov),'remaining',N*N-len(cov))
# print remaining grid as ascii perhaps
with open('pattern_best.json','w') as f: json.dump(placed,f)
