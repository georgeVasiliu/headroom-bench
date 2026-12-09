import itertools, sys
q=5
pts=[]
for v in itertools.product(range(q),repeat=3):
    if v==(0,0,0): continue
    for c in v:
        if c!=0:
            inv=pow(c,-1,q); nv=tuple((x*inv)%q for x in v); break
    if nv not in pts: pts.append(nv)
pts.sort()
def dot(a,b): return sum(x*y for x,y in zip(a,b))%q
lines=[[i for i,p in enumerate(pts) if dot(a,p)==0] for a in pts]
edges=set()
for j,L in enumerate(lines):
    for i in L: edges.add((i,31+j))
# Heawood glued at vertex 0: 7 points (0 shared + 6 new), 7 lines new
fano=[[0,1,2],[0,3,4],[0,5,6],[1,3,5],[1,4,6],[2,3,6],[2,4,5]]
newpt={0:0}
nxt=62
for i in range(7):
    if i!=0: newpt[i]=nxt; nxt+=1
for j in range(7):
    ln=nxt; nxt+=1
    for i in fano[j]: edges.add((newpt[i],ln))
# triangle at 0: vertices 0, 75, 76
edges.add((0,75)); edges.add((0,76)); edges.add((75,76))
print("nxt",nxt,file=sys.stderr)
print("edges",len(edges),file=sys.stderr)
assert nxt==75
open('solution.txt','w').write('\n'.join(f"{min(a,b)} {max(a,b)}" for a,b in sorted(edges))+'\n')
