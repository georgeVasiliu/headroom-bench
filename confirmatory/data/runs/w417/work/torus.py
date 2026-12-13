import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def tile(W,H,limit=1):
    pls=set()
    for s in S:
        for dy in range(H):
            for dx in range(W):
                m=0
                for x,y in s:
                    m|=1<<(((y+dy)%H)*W+((x+dx)%W))
                if bin(m).count('1')==7: pls.add(m)
    pls=list(pls)
    bycell=[[] for _ in range(W*H)]
    for m in pls:
        for c in range(W*H):
            if m>>c&1: bycell[c].append(m)
    full=(1<<(W*H))-1
    sols=[]
    def dfs(used,sol):
        if len(sols)>=limit: return
        if used==full: sols.append(list(sol)); return
        c=0
        while used>>c&1: c+=1
        for m in bycell[c]:
            if m&used==0:
                sol.append(m); dfs(used|m,sol); sol.pop()
                if len(sols)>=limit: return
    dfs(0,[])
    return sols
for H in range(1,15):
    for W in range(1,15):
        if (W*H)%7: continue
        if W*H>100: continue
        r=tile(W,H,1)
        print(W,H,"TILABLE" if r else "no", flush=True)
