import sys,time
P = [(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
cur=list(P); shapes=set()
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
SH=sorted(shapes)

def solve(W,H,tlimit=5.0):
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    N=W*H
    if N%7: return None
    # placements as bitmask, for each cell list of masks covering it
    bycell=[[] for _ in range(N)]
    for s in SH:
        for dx in range(W):
            for dy in range(H):
                cs=[(x+dx,y+dy) for x,y in s]
                if all(0<=x<W and 0<=y<H for x,y in cs):
                    m=0
                    for c in cs: m|=1<<idx[c]
                    for c in cs: bycell[idx[c]].append(m)
    full=(1<<N)-1
    t0=time.time()
    sol=[]
    def rec(covered):
        if covered==full: return True
        if time.time()-t0>tlimit: raise TimeoutError
        # first empty
        i=0
        while covered>>i & 1: i+=1
        for m in bycell[i]:
            if m & covered==0:
                sol.append(m)
                if rec(covered|m): return True
                sol.pop()
        return False
    try:
        ok=rec(0)
    except TimeoutError:
        return 'TO'
    return ok

for W in range(1,16):
    for H in range(1,16):
        if (W*H)%7: continue
        r=solve(W,H,2.0)
        if r: print(W,H,r)
