P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def tsolve(w,h):
    cells=w*h; full=(1<<cells)-1
    cov=[[] for _ in range(cells)]; seen=set(); info={}
    for si,s in enumerate(shapes):
        for oy in range(h):
            for ox in range(w):
                m=0
                for (x,y) in s: m|=1<<((y+oy)%h*w+(x+ox)%w)
                if m in seen: continue
                seen.add(m); info[m]=(si,ox,oy)
                for i in range(cells):
                    if m>>i&1: cov[i].append(m)
    sol=[]
    def rec(used):
        if used==full: return True
        free=~used&full; i=(free&-free).bit_length()-1
        for m in cov[i]:
            if m&used==0:
                sol.append(m)
                if rec(used|m): return True
                sol.pop()
        return False
    assert rec(0)
    return [info[m] for m in sol]
t=tsolve(7,14)
print(len(t))
for si,ox,oy in t: print(si,ox,oy)
