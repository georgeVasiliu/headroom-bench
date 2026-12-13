import sys
sys.setrecursionlimit(10000)
PIECE=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)

def solve(W,H,limit=1):
    N=W*H
    if N%7: return 0,None
    board=[0]*H
    full=(1<<W)-1
    sols=[]
    def dfs():
        if len(sols)>=limit: return True
        # find first empty cell row-major
        y=None
        for yy in range(H):
            if board[yy]!=full:
                y=yy; break
        if y is None:
            sols.append(list(cur_pl)); return True
        x=0
        while board[y]>>x &1: x+=1
        for s in shapes:
            # anchor: lexicographically smallest (y,x)
            a=min(s)
            ok=True; pl=[]
            for (dx,dy) in s:
                px=x+dx-a[0]; py=y+dy-a[1]
                if px<0 or px>=W or py<0 or py>=H: ok=False;break
                if board[py]>>px&1: ok=False;break
                pl.append((px,py))
            if not ok: continue
            for (px,py) in pl: board[py]|=1<<px
            cur_pl.append(s)
            if dfs(): 
                if len(sols)>=limit: 
                    for (px,py) in pl: board[py]&=~(1<<px)
                    cur_pl.pop()
                    return True
            for (px,py) in pl: board[py]&=~(1<<px)
            cur_pl.pop()
        return False
    cur_pl=[]
    dfs()
    return len(sols),sols

for (W,H) in [(7,4),(4,7),(7,8),(14,4),(4,14),(7,12),(21,4),(28,7),(7,16),(7,20),(7,24),(7,28),(7,32),(7,36),(7,40),(7,44),(7,47),(35,7),(42,7),(49,7),(14,7),(21,7),(28,7),(14,14),(21,14)]:
    n,s=solve(W,H,1)
    print(W,H,'tileable' if n else 'NO')
