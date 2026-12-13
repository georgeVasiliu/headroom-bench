import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)

def tile(W,H,limit=1):
    # cells index y*W+x
    N=W*H
    if N%7: return 0
    cells=[(i%W,i//W) for i in range(N)]
    place={}
    sols=[]
    for i,(x,y) in enumerate(cells):
        opts=[]
        for s in shapes:
            for ox,oy in [(0,0)]:
                pass
            for px,py in s:
                ox,oy=x-px,y-py
                cs=[(ox+a,oy+b) for a,b in s]
                if all(0<=a<W and 0<=b<H for a,b in cs):
                    m=0
                    for a,b in cs: m|=1<<(b*W+a)
                    opts.append(m)
        place[i]=sorted(set(opts))
    full=(1<<N)-1
    res=[]
    def dfs(used,cnt):
        if used==full:
            res.append(cnt); return True
        # first uncovered
        i=0
        while used>>i &1: i+=1
        for m in place[i]:
            if m & used: continue
            if dfs(used|m,cnt+1): return True
        return False
    if dfs(0,0): return 1
    return 0

for W in range(1,15):
  for H in range(1,15):
    if (W*H)%7==0 and W*H<=140:
        r=tile(W,H)
        if r: print(W,H,"tileable")
