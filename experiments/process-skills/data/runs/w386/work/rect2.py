P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    S=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
    return [sorted(s) for s in S]
O=orients()
def solve(W,H,count=False):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    n=len(cells)
    if n%7: return None,0
    pls=[]
    for o in O:
        w=max(x for x,y in o); h=max(y for x,y in o)
        for dx in range(W-w):
            for dy in range(H-h):
                pls.append([(x+dx,y+dy) for x,y in o])
    at=[[] for _ in range(n)]
    for pi,pl in enumerate(pls):
        for c in pl:
            at[idx[c]].append(pi)
    covered=[False]*n
    res=[]
    nodes=[0]
    def dfs():
        nodes[0]+=1
        i=0
        while i<n and covered[i]: i+=1
        if i==n: return True
        for pi in at[i]:
            pl=pls[pi]
            if any(covered[idx[c]] for c in pl): continue
            for c in pl: covered[idx[c]]=True
            res.append(pl)
            if dfs(): return True
            res.pop()
            for c in pl: covered[idx[c]]=False
        return False
    ok=dfs()
    return (res if ok else None), nodes[0]
