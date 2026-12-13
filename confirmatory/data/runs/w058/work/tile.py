import sys, itertools
sys.setrecursionlimit(10000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def solve(w,h,ox,oy,target=None,maxtime=None):
    import time
    t0=time.time()
    n=w*h
    idx=lambda x,y: y*w+x
    par=[ (x+ox+y+oy)&1 for y in range(h) for x in range(w)]
    evenmask=0
    for i,p in enumerate(par):
        if p==0: evenmask|=1<<i
    place=[]   # (mask, cells list)
    for s in shapes:
        mw=max(c[0] for c in s)+1; mh=max(c[1] for c in s)+1
        for ty in range(h-mh+1):
            for tx in range(w-mw+1):
                cells=[(tx+c[0]+ox, ty+c[1]+oy) for c in s]
                m=0
                for (x,y) in cells: m|=1<<idx(x-ox,y-oy)
                place.append((m,cells))
    bycell=[[] for _ in range(n)]
    for pi,(m,cells) in enumerate(place):
        for i in range(n):
            if m>>i&1: bycell[i].append(pi)
    best=[0,None]
    nodes=[0]
    full=(1<<n)-1
    def rec(covered, cur_cells):
        nodes[0]+=1
        if maxtime and nodes[0]%2000==0 and time.time()-t0>maxtime: raise TimeoutError
        unc=full & ~covered
        if unc==0:
            k=len(cur_cells)
            if k>best[0]: best[0]=k; best[1]=list(cur_cells)
            return
        # bound
        ev=(unc & evenmask).bit_count()
        if len(cur_cells)+ev//4 <= best[0]: return
        i=(unc & -unc).bit_length()-1
        opts=bycell[i]
        for pi in opts:
            m=place[pi][0]
            if m & covered: continue
            cur_cells.append(place[pi][1])
            rec(covered|m, cur_cells)
            cur_cells.pop()
        if par[i]==1:
            rec(covered|(1<<i), cur_cells)
    try:
        rec(0,[])
    except TimeoutError:
        pass
    return best[0],best[1],nodes[0],time.time()-t0

if __name__=='__main__':
    w,h,ox,oy=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
    b,cells,nodes,dt=solve(w,h,ox,oy,maxtime=60)
    print("pieces",b,"nodes",nodes,"time",round(dt,2))
    for c in cells or []:
        print(' '.join('%d %d'%p for p in c))
