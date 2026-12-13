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

def best(W,H,deadline):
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
    N=len(order)
    bestn=[0]; bestsol=[[]]; nodes=[0]
    placed=[]
    def dfs(k,empty):
        nodes[0]+=1
        if nodes[0]%5000==0 and time.time()>deadline: raise TimeoutError
        if len(placed)>bestn[0]:
            bestn[0]=len(placed); bestsol[0]=list(placed)
        if len(placed)+empty//7<=bestn[0]: return
        while k<N and occ[order[k][0]][order[k][1]]: k+=1
        if k==N: return
        c=order[k]
        any_=False
        for cells in percell.get(c,[]):
            if all(not occ[x][y] for x,y in cells):
                for x,y in cells: occ[x][y]=True
                placed.append(cells)
                dfs(k+1,empty-7)
                placed.pop()
                for x,y in cells: occ[x][y]=False
        # leave c empty
        occ[c[0]][c[1]]=True
        dfs(k+1,empty-1)
        occ[c[0]][c[1]]=False
    try: dfs(0,W*H)
    except TimeoutError: return None,None,None
    return bestn[0],bestsol[0],nodes[0]

deadline=time.time()+float(sys.argv[1])
for W,H in [(7,7),(8,8),(9,9),(10,10),(7,14),(8,14),(14,14)]:
    t=time.time()
    b,s,n=best(W,H,deadline)
    print(W,H,"best",b,"of",W*H//7,"nodes",n,"time",round(time.time()-t,2),flush=True)
    if b is None: break
