import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    s=set()
    cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        for v in (cur,[(-x,y) for x,y in cur]):
            mx=min(c[0] for c in v); my=min(c[1] for c in v)
            s.add(tuple(sorted((x-mx,y-my) for x,y in v)))
    return sorted(s)
OR=orients()
print(len(OR))
def tile(W,H,tlimit=None):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    pls=[]
    for o in OR:
        w=max(c[0] for c in o); h=max(c[1] for c in o)
        for dx in range(W-w):
            for dy in range(H-h):
                pls.append(tuple(idx[(x+dx,y+dy)] for x,y in o))
    cover=[[] for _ in cells]
    for i,p in enumerate(pls):
        for c in p: cover[c].append(i)
    used=[False]*len(pls); res=[]
    def rec(rem):
        if rem==0: return True
        # pick first uncovered cell
        best=None; bl=None
        for c in range(len(cells)):
            if not freed[c]:
                pass
        return False
    occ=[False]*len(cells)
    import sys
    sys.setrecursionlimit(10000)
    def go(left):
        if left==0: return True
        # choose uncovered cell with fewest options
        bi=-1; bc=99
        for c in range(len(cells)):
            if not occ[c]:
                cnt=0
                for i in cover[c]:
                    if not used[i]: cnt+=1
                if cnt<bc:
                    bc=cnt; bi=c
                    if bc<=1: break
        if bc==0: return False
        for i in cover[bi]:
            if used[i]: continue
            used[i]=True
            for c in pls[i]: occ[c]=True
            res.append(i)
            if go(left-1): return True
            res.pop()
            for c in pls[i]: occ[c]=False
            used[i]=False
        return False
    if go(len(cells)//7):
        return [pls[i] for i in res]
    return None
for W,H in [(7,4),(7,3),(7,5),(7,6),(7,7),(7,8),(4,7),(5,7),(6,7),(8,7),(14,4),(7,14),(14,7)]:
    if W*H%7: continue
    r=tile(W,H)
    print(W,H,'OK' if r else 'no')
