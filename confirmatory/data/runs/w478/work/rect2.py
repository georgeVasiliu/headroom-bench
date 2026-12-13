import sys
sys.setrecursionlimit(10000)
PIECE=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
def orient():
    s=set(); cur=list(PIECE)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
S=orient()
# precompute placements for W,H
def solve(W,H,limit=1):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    N=len(cells)
    if N%7: return None
    placements=[]
    for s in S:
        w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
        for ox in range(W-w+1):
            for oy in range(H-h+1):
                m=0
                for (x,y) in s: m|=1<<idx[(x+ox,y+oy)]
                placements.append(m)
    bycell=[[] for _ in range(N)]
    for m in placements:
        for i in range(N):
            if m>>i&1: bycell[i].append(m)
    sols=[]
    def dfs(board, sol):
        if board==(1<<N)-1:
            sols.append(list(sol)); return len(sols)>=limit
        # first empty
        i=0
        while board>>i&1: i+=1
        for m in bycell[i]:
            if m&board==0:
                sol.append(m)
                if dfs(board|m,sol): return True
                sol.pop()
        return False
    dfs(0,[])
    return sols
for W,H in [(7,4),(4,7),(7,7),(7,8),(8,7),(14,4),(7,2),(7,3),(7,5),(7,6),(9,7),(11,7),(13,7),(14,7),(21,7),(7,14),(47,7)]:
    if W*H%7: print(W,H,"area not div"); continue
    r=solve(W,H,limit=1)
    print(W,H,"OK" if r else "no", len(r) if r else 0)
