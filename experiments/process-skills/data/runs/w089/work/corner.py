P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def rots(c):
    out=set(); cur=list(c)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        out.add(norm(cur)); out.add(norm([(-x,y) for x,y in cur]))
    return sorted(out)
S=rots(P)
W,H=20,20
for corner in [(0,0),(W-1,0),(0,H-1),(W-1,H-1)]:
    res=[]
    for s in S:
        mw=max(a for a,b in s); mh=max(b for a,b in s)
        for dx in range(W-mw):
            for dy in range(H-mh):
                cs=set((x+dx,y+dy) for x,y in s)
                if corner in cs: res.append(tuple(sorted(cs)))
    print(corner,len(res))
    for r in res[:10]: print("   ",r)
