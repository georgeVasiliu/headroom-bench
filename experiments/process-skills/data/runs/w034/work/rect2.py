exec(open('rect.py').read().split('for W,H in')[0])
for W in range(1,22):
  for H in range(W,22):
    if W*H%7==0 and W*H<=300:
      r=solve(W,H,timeout=2)
      if r: print(W,H,'YES')
      elif r is None: print(W,H,'timeout')
