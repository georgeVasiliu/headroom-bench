import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
orients=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    orients.add(norm(cur)); orients.add(norm([(-x,y) for x,y in cur]))
orients=sorted(orients)
print(len(orients))
def tile(W,H,limit=2000000):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    N=W*H
    plac=[]
    for (ox,oy) in [(0,0)]:
        for o in orients:
            for dx in range(W):
                for dy in range(H):
                    cs=[(x+dx,y+dy) for x,y in o]
                    if all(0<=x<W and 0<=y<H for x,y in cs):
                        m=0
                        for c in cs: m|=1<<idx[c]
                        plac.append(m)
    plac=list(set(plac))
    cellmask=[[] for _ in range(N)]
    for i,m in enumerate(plac):
        for j in range(N):
            if m>>j&1: cellmask[j].append(i)
    full=(1<<N)-1
    sol=[]
    cnt=[0]
    def dfs(used):
        cnt[0]+=1
        if cnt[0]>limit: raise TimeoutError
        if used==full: return True
        j=0
        while used>>j&1: j+=1
        for i in cellmask[j]:
            m=plac[i]
            if m & used: continue
            sol.append(m)
            if dfs(used|m): return True
            sol.pop()
        return False
    try:
        ok=dfs(0)
    except TimeoutError:
        return None,None
    return ok, sol

for W,H in [(7,1),(7,2),(7,3),(7,4),(7,5),(7,6),(7,7),(14,2),(14,3),(14,4),(7,8),(7,9),(7,10),(21,2),(21,3),(14,5),(14,6),(28,2)]:
    ok,sol=tile(W,H)
    print(W,H,ok, None if sol is None else len(sol))
