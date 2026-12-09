import sys, time
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set()
cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur))
    shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def solve(H,W,tlim=20.0):
    # cells indexed r*W+c
    N=H*W
    if N%7: return None
    placements=[]  # list of (mask, cells)
    for s in shapes:
        mh=max(c[1] for c in s); mw=max(c[0] for c in s)
        for r in range(H-mh):
            for c in range(W-mw):
                cells=[(r+dy)*W+(c+dx) for (dx,dy) in s]
                placements.append((cells,))
    bycell=[[] for _ in range(N)]
    for i,pl in enumerate(placements):
        for c in pl[0]:
            bycell[c].append(i)
    board=[0]*N
    res=[]
    t0=time.time()
    def rec(empty):
        if time.time()-t0>tlim: raise TimeoutError
        if empty==0: return True
        # first empty
        c=board.index(0)
        for i in bycell[c]:
            cells=placements[i][0]
            ok=True
            for x in cells:
                if board[x]: ok=False; break
            if not ok: continue
            for x in cells: board[x]=1
            res.append(cells)
            if rec(empty-7): return True
            res.pop()
            for x in cells: board[x]=0
        return False
    try:
        if rec(N): return res
    except TimeoutError:
        return None
    return None

if __name__=='__main__':
    H=int(sys.argv[1]); W=int(sys.argv[2]); tl=float(sys.argv[3]) if len(sys.argv)>3 else 20
    r=solve(H,W,tl)
    print(H,W,'OK' if r else 'FAIL')
    if r:
        g=[['.']*W for _ in range(H)]
        for k,cells in enumerate(r):
            ch=chr(ord('a')+k%26)
            for x in cells: g[x//W][x%W]=ch
        for row in g: print(''.join(row))
