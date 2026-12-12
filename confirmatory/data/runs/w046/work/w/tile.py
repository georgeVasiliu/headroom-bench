import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur))
    shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
print(len(shapes))
for s in shapes: print(s)

def placements(w,h):
    out=[]
    for s in shapes:
        sw=max(p[0] for p in s); sh=max(p[1] for p in s)
        for dx in range(w-sw):
            for dy in range(h-sh):
                m=0
                for (x,y) in s: m|=1<<((dy+y)*w+(dx+x))
                out.append(m)
    return out

def solve(w,h,limit=None):
    full=(1<<(w*h))-1
    pl=placements(w,h)
    bycell=[[] for _ in range(w*h)]
    for m in pl:
        for i in range(w*h):
            if m>>i&1: bycell[i].append(m)
    res=[]
    def rec(occ):
        if occ==full:
            return True
        # first empty
        i=0
        while occ>>i&1: i+=1
        for m in bycell[i]:
            if m&occ==0:
                res.append(m)
                if rec(occ|m): return True
                res.pop()
        return False
    if rec(0):
        return res
    return None

for (w,h) in [(7,2),(7,4),(7,6),(7,7),(3,7),(4,7),(6,7),(2,7),(7,14),(14,14),(7,3),(4,14),(6,14),(10,7),(9,7),(5,7),(7,5)]:
    if (w*h)%7: 
        print(w,h,"area not mult of 7"); continue
    r=solve(w,h)
    print(w,h,"OK" if r else "NO", len(r) if r else 0, flush=True)
