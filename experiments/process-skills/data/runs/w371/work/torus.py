import sys,time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return [list(o) for o in s]
O=orients()
def tsolve(W,H,limit=1):
    N=W*H
    if N%7: return []
    pls=set()
    for o in O:
        for dx in range(W):
            for dy in range(H):
                cells=tuple(sorted(((x+dx)%W)*H+((y+dy)%H) for x,y in o))
                if len(set(cells))==7: pls.add(cells)
    pl=[list(p) for p in pls]
    bycell=[[] for _ in range(N)]
    for i,p in enumerate(pl):
        for c in p: bycell[c].append(i)
    used=[False]*N
    sols=[]
    def rec(rem,cur):
        if not rem:
            sols.append(cur[:]); return True
        best=None;bl=None
        for c in rem:
            l=[i for i in bycell[c] if not any(used[x] for x in pl[i])]
            if bl is None or len(l)<bl:
                bl=len(l);best=c
                if bl==0: return False
        for i in bycell[best]:
            p=pl[i]
            if any(used[x] for x in p): continue
            for x in p: used[x]=True
            cur.append(p)
            if rec([c for c in rem if c not in p],cur): return True
            cur.pop()
            for x in p: used[x]=False
        return False
    rec(list(range(N)),[])
    return sols
for W,H in [(7,7),(14,7),(14,14),(21,14),(28,14),(21,21),(47,7),(47,14),(47,21),(47,42)]:
    t=time.time(); s=tsolve(W,H); print(W,H,'ok' if s else 'no',round(time.time()-t,2)); sys.stdout.flush()
