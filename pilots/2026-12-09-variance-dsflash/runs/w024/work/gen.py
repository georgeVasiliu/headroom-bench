import itertools, sys
# PG(2,5): points = 1-dim subspaces of F_5^3
q=5
pts=[]
for v in itertools.product(range(q),repeat=3):
    if v==(0,0,0): continue
    # normalize: first nonzero coord =1
    for c in v:
        if c!=0:
            inv=pow(c,-1,q); nv=tuple((x*inv)%q for x in v); break
    if nv not in pts: pts.append(nv)
pts.sort()
print("points",len(pts),file=sys.stderr)
def dot(a,b): return sum(x*y for x,y in zip(a,b))%q
# lines: for each point-normal a (1-dim subspace), line = {p: a.p=0}
lines=[]
for a in pts:
    L=[i for i,p in enumerate(pts) if dot(a,p)==0]
    lines.append(L)
print("lines",len(lines),[len(L) for L in lines][:5],file=sys.stderr)
edges=set()
# vertex 0..30 points, 31..61 lines
for j,L in enumerate(lines):
    for i in L:
        edges.add((min(i,31+j),max(i,31+j)))
print("pg edges",len(edges),file=sys.stderr)
# Fano plane incidence: 7 points 0..6, lines triples
fano=[[0,1,2],[0,3,4],[0,5,6],[1,3,5],[1,4,6],[2,3,6],[2,4,5]]
# Heawood on vertices 62..75 (7 points 62..68, 7 lines 69..75)
for j,L in enumerate(fano):
    for i in L:
        a,b=62+i,69+j
        edges.add((min(a,b),max(a,b)))
print("total",len(edges),file=sys.stderr)
# triangle on vertices 0,76 and... need 2 new vertices: 76 and? we have 62..75 used -> 76 only.
# total vertices used: 0..75 = 76. add vertex 76: attach triangle to vertex 0 needs 2 new vertices.
# Instead: 77 vertices: use 0..75 for PG+fano (76 vertices), plus vertex 76 attached to 0 (pendant)
edges.add((0,76))
print("total",len(edges),file=sys.stderr)
open('cand_pg.txt','w').write('\n'.join(f"{a} {b}" for a,b in sorted(edges))+'\n')
