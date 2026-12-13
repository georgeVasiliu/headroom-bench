import sys
from collections import Counter
P=[tuple(map(int,l.split())) for l in open(sys.argv[1]) if l.strip()]
print("len",len(P))
c=Counter(z for x,y,z in P)
print("per z:",[c.get(z,0) for z in range(9)])
c=Counter(y for x,y,z in P)
print("per y:",[c.get(y,0) for y in range(8)])
c=Counter(x for x,y,z in P)
print("per x:",[c.get(x,0) for x in range(7)])
