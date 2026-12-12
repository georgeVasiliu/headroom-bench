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
W=H=7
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
cnt=[0]
def dfs(k,placed,depth=0):
    cnt[0]+=1
    while k<len(order) and occ[order[k][0]][order[k][1]]: k+=1
    if k==len(order):
        print("SOL",placed); return True
    c=order[k]
    feas=0
    for cells in percell.get(c,[]):
        if all(not occ[x][y] for x,y in cells):
            feas+=1
            for x,y in cells: occ[x][y]=True
            placed.append(cells)
            if dfs(k+1,placed,depth+1): return True
            placed.pop()
            for x,y in cells: occ[x][y]=False
    if depth<2: print("depth",depth,"cell",c,"feasible",feas,"of",len(percell.get(c,[])))
    return False
print(dfs(0,[]),cnt)
