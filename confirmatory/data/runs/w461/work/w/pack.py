import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    out=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        out.add(norm(cur)); out.add(norm([(-x,y) for x,y in cur]))
    return sorted(out)
O=orients()
def placements(W,H,minx=0,miny=0):
    res=[]
    for o in O:
        w=max(x for x,y in o); h=max(y for x,y in o)
        for dx in range(W-w):
            for dy in range(H-h):
                res.append(frozenset((x+dx+minx,y+dy+miny) for x,y in o))
    return res
def best_pack(W,H,limit=None):
    pl=placements(W,H); cells=[(x,y) for y in range(H) for x in range(W)]
    best=[0,None]
    def rec(covered,cnt,used):
        if cnt>best[0]:
            best[0]=cnt; best[1]=list(used)
            if limit and cnt>=limit: return True
        free=None
        for c in cells:
            if c not in covered: free=c;break
        if free is None: return False
        for p in pl:
            if free in p and not (p & covered):
                used.append(p)
                if rec(covered|p,cnt+1,used): return True
                used.pop()
        return False
    rec(frozenset(),0,[])
    return best
if __name__=="__main__":
    for W,H in [(3,3),(7,3),(7,4),(4,4),(8,4),(6,4),(7,7),(9,7),(10,10),(8,8),(11,11),(14,4),(12,4),(5,4),(6,5),(7,5),(9,4)]:
        b=best_pack(W,H)
        print(W,H,"max",b[0],"of",W*H//7)
