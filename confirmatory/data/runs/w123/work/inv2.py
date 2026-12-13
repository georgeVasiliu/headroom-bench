from lib import OR
from itertools import product
from collections import Counter
vecs=set()
for o in OR:
    for dx in range(2):
        for dy in range(2):
            c=Counter((((x+dx)%2,(y+dy)%2) for x,y in o))
            vecs.add(tuple(c[(a,b)] for a in range(2) for b in range(2)))
for v in sorted(vecs): print(v)
