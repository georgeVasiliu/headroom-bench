import sys
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(shapes)

def solve(W,H,limit=1,timeout=None):
    import time
    t0=time.time()
    N=W*H
    full=(1<<N)-1
    plac=set()
    for s in SH:
        for dx in range(W):
            for dy in range(H):
                m=0
                for (x,y) in s: m|=1<<(((dy+y)%H)*W+(dx+x)%W)
                plac.add(m)
    plac=sorted(plac)
    sols=[]
    def rec(mask,acc):
        if len(sols)>=limit: return
        if mask==full:
            sols.append(list(acc)); return
        inv=(~mask)&full
        low=inv&-inv
        i=low.bit_length()-1
        for m in plac:
            if m&low and not(m&mask):
                acc.append(m); rec(mask|m,acc); acc.pop()
                if len(sols)>=limit: return
    rec(0,[])
    return sols

res=[]
for W in range(2,15):
    for H in range(2,15):
        if W*H%7: continue
        s=solve(W,H,1)
        if s: res.append((W,H))
print("tileable tori:",res)
