import sys
sys.setrecursionlimit(10000)
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def tile(W,H,limit=1):
    N=W*H
    full=(1<<N)-1
    pl=set()
    for s in shapes:
        mw=max(a for a,b in s); mh=max(b for a,b in s)
        for dx in range(W-mw):
            for dy in range(H-mh):
                m=0
                for a,b in s: m|=1<<((b+dy)*W+a+dx)
                pl.add(m)
    pl=sorted(pl)
    bycell=[[] for _ in range(N)]
    for m in pl:
        mm=m
        while mm:
            lb=mm&-mm; i=lb.bit_length()-1; mm^=lb
            bycell[i].append(m)
    sols=[]
    def rec(occ):
        if occ==full:
            return True
        # lowest free cell
        inv=(~occ)&full
        lb=inv&-inv; i=lb.bit_length()-1
        for m in bycell[i]:
            if m&occ==0:
                if rec(occ|m): 
                    sols.append(m)
                    return True
        return False
    ok=rec(0)
    return ok

for (W,H) in [(7,4),(4,7),(7,7),(7,8),(8,7),(14,14),(7,2),(7,3),(3,7),(5,7),(7,5),(7,6),(6,7),(2,7),(1,7),(14,7),(7,14),(4,14),(21,21)]:
    if (W*H)%7: print(W,H,'area not mult'); continue
    print(W,H,tile(W,H),flush=True)
