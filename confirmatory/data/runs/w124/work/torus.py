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

def torus(m,n):
    occ=[[False]*n for _ in range(m)]
    percell={}
    for s in shapes:
        for dx in range(m):
            for dy in range(n):
                cells=frozenset(((x+dx)%m,(y+dy)%n) for x,y in s)
                for c in cells:
                    percell.setdefault(c,set()).add(cells)
    percell={k:sorted(v) for k,v in percell.items()}
    order=[(x,y) for x in range(m) for y in range(n)]
    sols=[]
    def dfs(k,placed):
        while k<len(order) and occ[order[k][0]][order[k][1]]: k+=1
        if k==len(order):
            sols.append(list(placed)); return True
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
    return sols

for m in range(1,13):
    for n in range(m,13):
        if m*n%7: continue
        s=torus(m,n)
        print(m,n,"area",m*n,"pieces",len(s[0]) if s else 0,"of",m*n//7,flush=True)
