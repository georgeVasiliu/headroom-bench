import sys
sys.setrecursionlimit(100000)
P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
def tile(a,b,cap=200000):
    N=a*b; full=(1<<N)-1
    pl=set()
    for s in shapes:
        for dx in range(a):
            for dy in range(b):
                m=0
                for x,y in s:
                    m|=1<<(((y+dy)%b)*a+((x+dx)%a))
                pl.add(m)
    pl=sorted(pl)
    bycell=[[] for _ in range(N)]
    for m in pl:
        mm=m
        while mm:
            lb=mm&-mm; i=lb.bit_length()-1; mm^=lb
            bycell[i].append(m)
    nodes=[0]
    def rec(occ):
        nodes[0]+=1
        if nodes[0]>cap: raise TimeoutError
        if occ==full: return True
        inv=(~occ)&full
        # choose min-count cell
        mm=inv; bc=-1; bv=99
        while mm:
            lb=mm&-mm; i=lb.bit_length()-1; mm^=lb
            c=sum(1 for m in bycell[i] if m&occ==0)
            if c<bv: bv=c;bc=i
            if c==0: return False
        for m in bycell[bc]:
            if m&occ==0:
                if rec(occ|m): return True
        return False
    try: return rec(0),nodes[0]
    except TimeoutError: return None,nodes[0]
for a,b in [(7,4),(7,5),(4,7),(7,7),(7,8),(7,9),(7,10),(7,11),(7,12),(7,13),(7,14),(14,14),(8,7)]:
    if (a*b)%7: continue
    r,n=tile(a,b)
    print(a,b,r,n,flush=True)
