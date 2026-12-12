import sys
sys.setrecursionlimit(10000)
def solve(shapes,W,H):
    N=W*H; full=(1<<N)-1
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
    cnt=[0]
    def rec(occ):
        cnt[0]+=1
        if cnt[0]>3000000: raise TimeoutError
        if occ==full: return True
        inv=(~occ)&full
        lb=inv&-inv; i=lb.bit_length()-1
        for m in bycell[i]:
            if m&occ==0:
                if rec(occ|m): return True
        return False
    try: return rec(0)
    except TimeoutError: return None

# sanity: I-heptomino tiles 7x4
I=((0,0),(0,1),(0,2),(0,3),(0,4),(0,5),(0,6))
shI=set()
cur=list(I)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shI.add(tuple(sorted((a-min(x for x,y in cur),b-min(y for x,y in cur)) for a,b in cur)))
print('sanity I 7x4:',solve(sorted(shI),7,4))

P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
for W in range(1,29):
    for H in range(1,29):
        if (W*H)%7: continue
        r=solve(shapes,W,H)
        if r: print('TILED',W,H,flush=True)
