import sys, time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)

def solve(W,H,hmax,deadline):
    occ=[[False]*H for _ in range(W)]
    percell={}
    for s in shapes:
        w=max(x for x,y in s)+1; h=max(y for x,y in s)+1
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                cells=tuple((x+dx,y+dy) for x,y in s)
                for c in cells:
                    percell.setdefault(c,[]).append(cells)
    order=[(x,y) for x in range(W) for y in range(H)]
    holes=[]; placed=[]; nodes=[0]
    def dfs(k,h):
        nodes[0]+=1
        if nodes[0]%2000==0 and time.time()>deadline: raise TimeoutError
        while k<len(order) and occ[order[k][0]][order[k][1]]: k+=1
        if k==len(order): return True
        c=order[k]
        for cells in percell.get(c,[]):
            if all(not occ[x][y] for x,y in cells):
                for x,y in cells: occ[x][y]=True
                placed.append(cells)
                if dfs(k+1,h): return True
                placed.pop()
                for x,y in cells: occ[x][y]=False
        if h<hmax:
            occ[c[0]][c[1]]=True
            holes.append(c)
            if dfs(k+1,h+1): return True
            holes.pop()
            occ[c[0]][c[1]]=False
        return False
    try: r=dfs(0,0)
    except TimeoutError: return None,None
    return r,list(holes)

deadline=time.time()+float(sys.argv[1])
for W in range(4,11):
    for H in range(W,11):
        area=W*H
        found=None
        for h in range(0,8):
            if (area-h)%7: continue
            if time.time()>deadline: break
            r,hh=solve(W,H,h,deadline)
            if r is None: print("TIMEOUT",W,H,"h",h,flush=True); found="TO"; break
            if r: found=h; break
        print(W,H,"area",area,"minholes",found,"pieces",(area-found)//7 if isinstance(found,int) else found,flush=True)
