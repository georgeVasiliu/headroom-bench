import json
pat=json.load(open('pattern714.json'))
W,H=7,14
N=47
best=None
for sx in range(7):
  for sy in range(14):
    tiles=[]
    # translations: tile cells (x,y) -> (x+7a+sx, y+14b+sy)
    for a in range(-1,8):
      for b in range(-1,5):
        for t in pat:
          cs=[(x+7*a+sx, y+14*b+sy) for x,y in t]
          if all(0<=x<N and 0<=y<N for x,y in cs):
            tiles.append(tuple(cs))
    # check disjointness and count
    used=set(); ok=True
    for cs in tiles:
      for c in cs:
        if c in used: ok=False
        used.add(c)
    print(sx,sy,len(tiles),len(used),ok)
    if best is None or len(tiles)>best[0]: best=(len(tiles),sx,sy)
print("best",best)
