import random
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)

def tsolve(w,h,limit=1,tries=200000):
    cells=w*h
    if cells%7: return None
    idx=lambda x,y:y*w+x
    full=(1<<cells)-1
    cov=[[] for _ in range(cells)]
    seen=set()
    for s in shapes:
        for oy in range(h):
            for ox in range(w):
                m=0
                for (x,y) in s: m|=1<<idx((x+ox)%w,(y+oy)%h)
                if m in seen: continue
                seen.add(m)
                for i in range(cells):
                    if m>>i&1: cov[i].append(m)
    cnt=0
    cur_sol=[]
    def rec(used):
        nonlocal cnt
        cnt+=1
        if cnt>tries: return False
        if used==full:
            return True
        free=~used&full; i=(free&-free).bit_length()-1
        for m in cov[i]:
            if m&used==0:
                cur_sol.append(m)
                if rec(used|m): return True
                cur_sol.pop()
        return False
    ok=rec(0)
    return cur_sol if ok else None

for w,h in [(7,4),(4,7),(7,7),(7,8),(8,7),(4,14),(14,4),(7,9),(9,7),(7,10),(10,7),(7,11),(7,12),(7,13),(7,14),(14,7),(7,2),(7,3),(7,5),(7,6),(7,15),(7,16),(7,17),(7,18),(7,19),(7,20),(7,21)]:
    if (w*h)%7: continue
    r=tsolve(w,h)
    print(w,h,"OK" if r else "NO", flush=True)
