import sys,time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def tile(h,w,tlim=10.0):
    # returns list of placements (as list of cells) or None; h=rows(y), w=cols(x)
    placements={}
    for s in shapes:
        sw=max(c[0] for c in s); sh=max(c[1] for c in s)
        if sw>=w or sh>=h: continue
        for dx in range(w-sw):
            for dy in range(h-sh):
                cells=[(c[0]+dx,c[1]+dy) for c in s]
                mask=0
                for (x,y) in cells: mask|=1<<(y*w+x)
                for (x,y) in cells:
                    placements.setdefault(y*w+x,[]).append((mask,cells))
    grid=[0]*h
    full=(1<<(h*w))-1
    t0=time.time()
    res=[]
    def dfs(covered):
        if covered==full: return True
        if time.time()-t0>tlim: raise TimeoutError
        # first empty cell
        free=(~covered)&full
        i=(free & -free).bit_length()-1
        for (mask,cells) in placements.get(i,()):
            if mask & covered: continue
            res.append(cells)
            if dfs(covered|mask): return True
            res.pop()
        return False
    try:
        ok=dfs(0)
    except TimeoutError:
        return 'TIME'
    return res if ok else None

if __name__=='__main__':
    for h in range(1,29):
        for w in range(h,29):
            if (h*w)%7: continue
            if h*w>203: continue
            r=tile(h,w,5.0)
            if r=='TIME': print(h,w,'TIME')
            elif r is None: print(h,w,'NO')
            else: print(h,w,'YES',len(r))
            sys.stdout.flush()
