import time
def solve_rect_generic(SH,W,H,timelimit=8.0):
    rows=[]
    for s in SH:
        w=max(c[0] for c in s)+1;h=max(c[1] for c in s)+1
        for ox in range(W-w+1):
            for oy in range(H-h+1):
                m=0
                for (x,y) in s: m|=1<<((x+ox)*H+(y+oy))
                rows.append(m)
    N=W*H; full=(1<<N)-1
    rows_by_cell=[[] for _ in range(N)]
    for i,m in enumerate(rows):
        mm=m
        while mm:
            b=mm&-mm; mm^=b
            rows_by_cell[b.bit_length()-1].append(m)
    t0=time.time();sol=[]
    def rec(covered):
        if time.time()-t0>timelimit: raise TimeoutError
        if covered==full: return True
        unc=full&~covered;bestlist=None;u=unc
        while u:
            b=u&-u;ci=b.bit_length()-1;u^=b
            lst=[m for m in rows_by_cell[ci] if not (m&covered)]
            if bestlist is None or len(lst)<len(bestlist):
                bestlist=lst
                if not lst: return False
        for m in bestlist:
            sol.append(m)
            if rec(covered|m): return True
            sol.pop()
        return False
    try: ok=rec(0)
    except TimeoutError: return None
    return sol if ok else False

# domino test
SH=[((0,0),(1,0)),((0,0),(0,1))]
print("domino 4x4:",len(solve_rect_generic(SH,4,4)) )
# L tromino
SH=[((0,0),(0,1),(1,1))]
print("L-tromino 3x3(area9):",solve_rect_generic(SH,3,3) and len(solve_rect_generic(SH,3,3)))
