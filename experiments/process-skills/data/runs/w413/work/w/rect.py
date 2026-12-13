import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
print(len(shapes))
# all placements (dx,dy, mask bits) within a width w and height w? we do profile DP
def tileable(w,h):
    # cells indexed r*w+c ; profile: occupancy of current and next... use standard: mask over w cells of current row plus future rows? 
    # simpler: recursion over cell index with dict state = frozenset of filled cells in window [i, i+? ] use mask of (h*w) bits? no.
    # Use approach: process cells in order; state = bitmask of the next W cells (W = max extent) filled status
    # We'll use generic: state is bitmask over positions i..i+L-1 where L = h*w? too big.
    # Instead: state bitmask of width w rows: track filled status of cells in rows r and r+1 ... but piece spans 4 rows.
    # Use standard: fill topmost-leftmost empty cell, place piece covering it; state = occupancy of rows r..r+3 restricted to columns.
    # Represent state as tuple of w-bit masks for next 4 rows.
    import functools
    full=(1<<w)-1
    rows=[0]*4
    from functools import lru_cache
    # do BFS/DFS with dict memo: state = tuple of masks for rows r..r+3 (r = current row index), col index c
    # Actually process linearly: maintain list of row masks for rows r..r+3 and current column c.
    seen={}
    def rec(rs, c, r):
        # rs: tuple of 4 masks for rows r..r+3 ; c: current column index in row r
        if r==h: return 1
        if c==w: return rec(rs[1:]+(0,), 0, r+1)
        if rs[0]>>c & 1: return rec(rs, c+1, r)
        key=(rs,c,r)
        if key in seen: return seen[key]
        tot=0
        for sh in shapes:
            for (ax,ay) in sh:
                dx=c-ax; dy=r-ay
                cells=[(x+dx,y+dy) for (x,y) in sh]
                ok=True
                for (x,y) in cells:
                    if not(0<=x<w and y<r+4 and y>=r): ok=False;break
                if not ok: continue
                # check occupancy
                nrs=list(rs)
                for (x,y) in cells:
                    rr=y-r
                    if nrs[rr]>>x &1: ok=False;break
                    nrs[rr]|=1<<x
                if not ok: continue
                tot+=rec(tuple(nrs), c+1, r)
        seen[key]=tot
        return tot
    return rec((0,0,0,0),0,0)
res={}
for w in range(1,17):
    for h in range(w,26):
        if (w*h)%7: continue
        t=tileable(w,h)
        if t: print(w,h,t, flush=True)
