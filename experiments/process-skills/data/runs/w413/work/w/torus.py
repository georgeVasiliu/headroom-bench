import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
def solve(w,h,maxt=200000):
    cells=[(x,y) for y in range(h) for x in range(w)]
    idx={c:i for i,c in enumerate(cells)}
    # placements: list of bitmasks (as python ints)
    pl=[]
    for sh in shapes:
        for dy in range(h):
            for dx in range(w):
                cs=[((dx+a)%w,(dy+b)%h) for (a,b) in sh]
                if len(set(cs))<7: continue
                m=0
                for c in cs: m|=1<<idx[c]
                pl.append(m)
    pl=sorted(set(pl))
    bycell=[[] for _ in cells]
    for m in pl:
        for i in range(w*h):
            if m>>i&1: bycell[i].append(m)
    full=(1<<(w*h))-1
    sols=[]
    cnt=[0]
    def rec(covered,cur):
        if covered==full:
            sols.append(list(cur)); return True
        # first empty
        i=0
        while covered>>i&1: i+=1
        for m in bycell[i]:
            if m & covered: continue
            cur.append(m)
            if rec(covered|m,cur): 
                cur.pop()
                return True
            cur.pop()
        return False
    ok=rec(0,[])
    return ok,sols
for w in range(1,11):
    for h in range(1,11):
        if (w*h)%7: continue
        ok,sols=solve(w,h)
        print(w,h,ok, flush=True)
