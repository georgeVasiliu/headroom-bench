import sys
exec(open('pat2.py').read().split('best=(0,None)')[0])
# pieces: list of tuples of (x,y) in big region
core=[p for p in pieces if all(0<=x<42 and 0<=y<42 for x,y in p)]
print("core pieces",len(core))
assert len(core)*7==42*42
lines=[]
for p in core:
    lines.append(' '.join('%d %d'%(x,y) for x,y in p))
for ln in open('L51.txt'):
    t=ln.split()
    if t: lines.append(' '.join(t))
open('solution.txt','w').write('\n'.join(lines)+'\n')
print("total",len(lines))
