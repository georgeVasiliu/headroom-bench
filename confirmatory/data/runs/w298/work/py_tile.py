import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
S=set(); cur=P
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def solve(W,H,limit=10**7):
    board=[[0]*W for _ in range(H)]
    cnt=[0]
    def rec():
        cnt[0]+=1
        if cnt[0]>limit: raise RuntimeError
        cell=None
        for y in range(H):
            for x in range(W):
                if not board[y][x]: cell=(x,y);break
            if cell: break
        if not cell: return True
        fx,fy=cell
        for s in S:
            for k in range(7):
                ox=fx-s[k][0]; oy=fy-s[k][1]
                cells=[(ox+a,oy+b) for a,b in s]
                if all(0<=x<W and 0<=y<H and not board[y][x] for x,y in cells):
                    for x,y in cells: board[y][x]=1
                    if rec(): return True
                    for x,y in cells: board[y][x]=0
        return False
    r=rec()
    return r,cnt[0]
for W,H in [(4,7),(7,4),(7,7),(7,14),(14,14)]:
    print(W,H,solve(W,H))
