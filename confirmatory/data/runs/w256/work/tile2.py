P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def tile(W,H,limit=2000000):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    bycell=[[] for _ in range(W*H)]
    for s in shapes:
        for ox in range(W):
            for oy in range(H):
                cs=[(x+ox,y+oy) for x,y in s]
                if all(0<=x<W and 0<=y<H for x,y in cs):
                    p=sum(1<<idx[c] for c in cs)
                    for c in cs: bycell[idx[c]].append(p)
    full=(1<<(W*H))-1
    cnt=[0]
    def rec(used):
        if used==full: return True
        cnt[0]+=1
        if cnt[0]>limit: raise TimeoutError
        i=0
        while used>>i & 1: i+=1
        for p in bycell[i]:
            if p & used==0:
                if rec(used|p): return True
        return False
    try: return rec(0)
    except TimeoutError: return "timeout"
import itertools
for a in range(2,16):
    for b in range(a,16):
        if a*b%7: continue
        r=tile(a,b)
        if r is not False: print(a,b,r)
print("done")
