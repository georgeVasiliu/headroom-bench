import sys
sys.setrecursionlimit(10000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)

def tile_rect(W,H,limit=2000000):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    n=len(cells)
    if n%7: return None
    # placements as bitmasks
    bycell=[[] for _ in range(n)]
    for s in shapes:
        mx=max(c[0] for c in s); my=max(c[1] for c in s)
        for ty in range(H-my):
            for tx in range(W-mx):
                m=0
                for (x,y) in s:
                    m|=1<<idx[(tx+x,ty+y)]
                for (x,y) in s:
                    bycell[idx[(tx+x,ty+y)]].append(m)
    full=(1<<n)-1
    sol=[]
    cnt=[0]
    def rec(used):
        if used==full: return True
        # pick uncovered cell with fewest options
        best=None;bestc=10**9
        rem=full & ~used
        i=0
        r=rem
        while r:
            if r&1:
                opts=[m for m in bycell[i] if not (m&used)]
                if len(opts)<bestc:
                    bestc=len(opts);best=i;bestopts=opts
                    if bestc<=1: break
            r>>=1; i+=1
        if bestc==0: return False
        for m in bestopts:
            sol.append(m)
            if rec(used|m): return True
            sol.pop()
        return False
    ok=rec(0)
    return sol if ok else None

for W in range(1,15):
    row=''
    for H in range(1,15):
        if (W*H)%7: row+='.'; continue
        r=tile_rect(W,H)
        row+= 'X' if r else 'o'
    print(W,row)
