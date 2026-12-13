import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
orients=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    orients.add(norm(cur)); orients.add(norm([(-x,y) for x,y in cur]))
orients=sorted(orients)

def solve_region(x0,y0,W,H,limit=3000000,ret_all=False):
    pls=[]
    for o in orients:
        for dx in range(x0,x0+W):
            for dy in range(y0,y0+H):
                cs=[(x+dx,y+dy) for x,y in o]
                if all(x0<=x<x0+W and y0<=y<y0+H for x,y in cs):
                    pls.append(frozenset(cs))
    pls=list(set(pls))
    ee=[(x,y) for y in range(y0,y0+H) for x in range(x0,x0+W) if x%2==0 and y%2==0]
    eeset=set(ee)
    bycell={c:[p for p in pls if c in p] for c in ee}
    need=len(ee)//3
    assert len(ee)%3==0
    nodes=[0]
    sol=[]
    def rec(used,chosen):
        nodes[0]+=1
        if nodes[0]>limit: raise TimeoutError
        if len(chosen)==need:
            return True
        # first uncovered
        for c in ee:
            if c not in used:
                first=c; break
        else:
            return False
        for p in bycell[first]:
            if not (p & used):
                chosen.append(p)
                if rec(used|p,chosen): return True
                chosen.pop()
        return False
    try:
        ok=rec(frozenset(),[])
    except TimeoutError:
        return None,None,nodes[0]
    return ok,sol,nodes[0]

for (x0,y0,W,H) in [(40,42,7,5),(44,36,3,11),(40,36,7,11),(36,42,11,5),(44,42,3,5),(36,36,11,11),(44,0,3,42)]:
    ok,sol,n=solve_region(x0,y0,W,H)
    print((x0,y0,W,H),ok,n)
