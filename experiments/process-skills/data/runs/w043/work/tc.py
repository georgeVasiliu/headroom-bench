import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def tile(W,H,limit=2000000):
    if (W*H)%7: return 'area'
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    pls=[]
    for s in S:
        mx=max(x for x,y in s); my=max(y for x,y in s)
        for dy in range(H-my):
            for dx in range(W-mx):
                pls.append(tuple(idx[(x+dx,y+dy)] for x,y in s))
    byc={}
    for i,p in enumerate(pls):
        for c in p: byc.setdefault(c,[]).append(i)
    cov=[0]*(W*H); cnt=[0]
    sys.setrecursionlimit(10000)
    def dfs():
        cnt[0]+=1
        if cnt[0]>limit: return False
        best=-1; bv=99
        for c in range(W*H):
            if cov[c]: continue
            v=0
            for i in byc[c]:
                if all(not cov[d] for d in pls[i]): v+=1
            if v<bv: bv=v;best=c
            if v==0: break
        if best<0: return True
        if bv==0: return False
        for i in byc[best]:
            p=pls[i]
            if all(not cov[d] for d in p):
                for d in p: cov[d]=1
                if dfs(): return True
                for d in p: cov[d]=0
                if cnt[0]>limit: return False
        return False
    r=dfs()
    return ('TILEABLE' if r else 'no')+f' nodes={cnt[0]}'
for (W,H) in [(7,4),(4,7),(7,7),(7,10),(7,13),(4,14),(7,16),(7,47),(5,7),(7,5),(10,7),(14,7),(21,7)]:
    print(W,H,tile(W,H,300000),flush=True)
