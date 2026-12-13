P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def tile(W,H,limit=1):
    cells=W*H
    pls=[]
    for s in shapes:
        w=max(x for x,y in s); h=max(y for x,y in s)
        for dx in range(W-w):
            for dy in range(H-h):
                pls.append(tuple(sorted((x+dx)*H+(y+dy) for x,y in s)))
    byc=[[] for _ in range(cells)]
    for i,p in enumerate(pls):
        for c in p: byc[c].append(i)
    sol=[]; covered=[False]*cells; res=[]; nodes=[0]
    def rec(cnt):
        nodes[0]+=1
        if cnt==0:
            res.append(list(sol)); return len(res)>=limit
        best=-1;besto=None
        for c in range(cells):
            if covered[c]: continue
            o=[i for i in byc[c] if not any(covered[x] for x in pls[i])]
            if best<0 or len(o)<len(besto):
                best=c;besto=o
                if len(o)==0: break
        if not besto: return False
        for i in besto:
            for c in pls[i]: covered[c]=True
            sol.append(i)
            if rec(cnt-7): return True
            sol.pop()
            for c in pls[i]: covered[c]=False
        return False
    ok=rec(cells)
    return ok,len(res),len(pls),nodes[0],res,pls,W,H
for (W,H) in [(4,7),(7,4),(7,7),(2,7),(1,7),(5,7),(3,7),(6,7),(7,8),(7,14)]:
    ok,nr,np_,nodes,res,pls,w,h=tile(W,H)
    print(W,H,ok,nr,np_,nodes)
