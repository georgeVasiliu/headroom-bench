import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
S=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def tile(W,H,limit=1):
    # placements as bitmasks over W*H
    pls=[]
    for s in S:
        for dy in range(-4,H+1):
            for dx in range(-4,W+1):
                cells=[(x+dx,y+dy) for x,y in s]
                if all(0<=x<W and 0<=y<H for x,y in cells):
                    m=0
                    for x,y in cells: m|=1<<(y*W+x)
                    pls.append(m)
    pls=list(set(pls))
    bycell=[[] for _ in range(W*H)]
    for i,m in enumerate(pls):
        for c in range(W*H):
            if m>>c&1: bycell[c].append(m)
    full=(1<<(W*H))-1
    sols=[]
    def dfs(used,sol):
        if len(sols)>=limit: return
        if used==full:
            sols.append(list(sol)); return
        c=0
        while used>>c&1: c+=1
        for m in bycell[c]:
            if m&used==0:
                sol.append(m); dfs(used|m,sol); sol.pop()
                if len(sols)>=limit: return
    dfs(0,[])
    return sols
for H in range(1,13):
    for W in range(1,13):
        if (W*H)%7: continue
        r=tile(W,H,1)
        if r: print(W,H,"TILABLE", [bin(m).count('1') for m in r[0]])
        sys.stdout.flush()
