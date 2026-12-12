from lib import OR
from collections import Counter
# 4-class parity counts per orientation
for o in OR:
    c=Counter(((x%2,y%2) for x,y in o))
    print(o, [c[(a,b)] for a in range(2) for b in range(2)])
print("board 47x47 classes (x%2,y%2):")
N=47
c=Counter(((x%2,y%2) for x in range(N) for y in range(N)))
print([c[(a,b)] for a in range(2) for b in range(2)])
