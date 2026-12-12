import sys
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

def tile(W,H,limit=1):
    occ=[[False]*H for _ in range(W)]
    sols=[]; nodes=[0]
    percell={}
    for s in shapes:
        w=max(x for x,y in s)+1; h=max(y for x,y in s)+1
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                cells=tuple((x+dx,y+dy) for x,y in s)
                for c in cells:
                    percell.setdefault(c,[]).append(cells)
    order=[(x,y) for x in range(W) for y in range(H)]
    def dfs(k,placed):
        nodes[0]+=1
        if len(sols)>=limit: return True
        while k<len(order) and occ[order[k][0]][order[k][1]]: k+=1
        if k==len(order):
            sols.append(list(placed)); return len(sols)>=limit
        c=order[k]
        for cells in percell.get(c,[]):
            if all(not occ[x][y] for x,y in cells):
                for x,y in cells: occ[x][y]=True
                placed.append(cells)
                if dfs(k+1,placed): return True
                placed.pop()
                for x,y in cells: occ[x][y]=False
        return False
    dfs(0,[])
    return sols,nodes[0]

for (W,H) in [(5,7),(7,5),(7,7),(4,7),(3,7)]:
    s,n=tile(W,H,1)
    print(W,H,bool(s),"nodes",n,flush=True)
