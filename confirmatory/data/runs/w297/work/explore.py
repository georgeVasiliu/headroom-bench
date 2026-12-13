import itertools, sys
from lib import build
n,M,C = build((7,8,9))
pc=int.bit_count
# column torus graph (x,y)
cols = [(x,y) for x in range(7) for y in range(8)]
cidx = {c:i for i,c in enumerate(cols)}
cmask = [0]*56
for (x,y) in cols:
    i = cidx[(x,y)]
    s=0
    for j in (cidx[((x+1)%7,y)], cidx[((x-1)%7,y)], cidx[(x,(y+1)%8)], cidx[(x,(y-1)%8)]):
        s |= 1<<j
    cmask[i]=s

def is_linforest(cells):
    # cells: list of indices in 56
    S=set(cells)
    deg={c:0 for c in cells}
    for c in cells:
        d = pc(cmask[c] & sum(1<<x for x in []) ) if False else 0
        nb = cmask[c]
        for o in cells:
            if nb>>o & 1: deg[c]+=1
    if any(d>2 for d in deg.values()): return False,None
    # check acyclic: count edges and components
    edges = sum(deg.values())//2
    # union-find
    par={c:c for c in cells}
    def find(a):
        while par[a]!=a: par[a]=par[par[a]]; a=par[a]
        return a
    for c in cells:
        nb=cmask[c]
        for o in cells:
            if o>c and (nb>>o&1):
                ra,rb=find(c),find(o)
                if ra==rb: return False,None
                par[ra]=rb
    comps = len({find(c) for c in cells})
    if edges != len(cells)-comps: return False,None
    return True, [c for c in cells if deg[c]<=1]

results=[]
for a in range(7):
  for d in range(1,7):
    for sz in (3,4,5):
      for S in itertools.combinations(range(7),sz):
        Sm = set(S)
        C0 = [cidx[(x,y)] for (x,y) in cols if (x + a*y) % 7 in Sm]
        ok, ends = is_linforest(C0)
        if not ok: continue
        ends=set(ends)
        shared_res = {v for v in range(7) if v in Sm and (v+d)%7 in Sm}
        shared = [cidx[(x,y)] for (x,y) in cols if (x+a*y)%7 in shared_res]
        if not all(c in ends for c in shared): continue
        if len(C0)+len(C0)-len(shared) > 56: continue
        # count components
        par={c:c for c in C0}
        def find(a2):
            while par[a2]!=a2: par[a2]=par[par[a2]]; a2=par[a2]
            return a2
        for c in C0:
            nb=cmask[c]
            for o in C0:
                if o>c and (nb>>o&1):
                    ra,rb=find(c),find(o); par[ra]=rb
        comps=len({find(c) for c in C0})
        results.append((9*len(C0), a,d,S,len(C0),len(shared),comps,len(shared_res)))
results.sort(reverse=True)
seen=set()
for r in results[:20]: print(r)
print("total candidates", len(results))
