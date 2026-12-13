import sys
exec(open('getpat.py').read())
pcs=[]
for pi in sol:
    pcs.append([cells[ci] for ci in plcs[pi]])
allc=set()
for pc in pcs:
    for c in pc: allc.add(c)
print("covered",len(allc),"of",7*14)
from collections import Counter
c=Counter()
for pc in pcs:
    for x in pc: c[x]+=1
print([ (k,v) for k,v in c.items() if v>1][:10])
for i,pc in enumerate(pcs): print(i,pc)
