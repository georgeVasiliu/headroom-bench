import sys
def make(w,h,shapes,verbose=False):
    def rec(rs,c,r):
        if r==h: return 1
        if c==w: return rec(rs[1:]+(0,),0,r+1)
        if rs[0]>>c&1: return rec(rs,c+1,r)
        tot=0
        for sh in shapes:
            for (ax,ay) in sh:
                dx=c-ax; dy=r-ay
                cells=[(x+dx,y+dy) for (x,y) in sh]
                if any(not(0<=x<w and r<=y<r+4) for (x,y) in cells): continue
                nrs=list(rs); ok=True
                for (x,y) in cells:
                    rr=y-r
                    if nrs[rr]>>x&1: ok=False;break
                    nrs[rr]|=1<<x
                if ok: tot+=rec(tuple(nrs),c+1,r)
        return tot
    return rec((0,0,0,0),0,0)
print("domino 4x4:", make(4,4,[((0,0),(1,0))]))
print("L-tromino 3x2:", make(3,2,[((0,0),(1,0),(0,1))]))
