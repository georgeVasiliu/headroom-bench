import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def tiling(W,H,limit=1):
    idx={(x,y):y*W+x for y in range(H) for x in range(W)}
    full=(1<<(W*H))-1
    by=[[0]*0 for _ in range(W*H)]
    pls=set()
    for s in shapes:
        mw=max(p[0] for p in s)+1; mh=max(p[1] for p in s)+1
        if mw>W or mh>H: continue
        for ox in range(W):
            for oy in range(H):
                m=0
                for dx,dy in s: m|=1<<idx[((ox+dx)%W,(oy+dy)%H)]
                if bin(m).count('1')!=7: continue
                pls.add(m)
    pls=sorted(pls)
    by=[[] for _ in range(W*H)]
    for m in pls:
        for i in range(W*H):
            if m>>i&1: by[i].append(m)
    sols=[]
    def rec(used,sol):
        if used==full:
            sols.append(list(sol)); return len(sols)>=limit
        i=0
        while used>>i&1: i+=1
        for m in by[i]:
            if m&used==0:
                sol.append(m)
                if rec(used|m,sol): return True
                sol.pop()
        return False
    rec(0,[])
    return sols
for W in range(3,16):
    for H in range(3,16):
        if W*H%7 or W>H: continue
        r=tiling(W,H,1)
        print(W,H,bool(r),flush=True)
