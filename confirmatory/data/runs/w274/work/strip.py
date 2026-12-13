import sys, random, time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        for v in (cur,[(-x,y) for x,y in cur]):
            mx=min(c[0] for c in v); my=min(c[1] for c in v)
            s.add(tuple(sorted((x-mx,y-my) for x,y in v)))
    return sorted(s)
OR=orients()
def solve(cells, holes, timelimit=20.0, seed=0):
    random.seed(seed)
    cells=sorted(cells)
    idx={c:i for i,c in enumerate(cells)}
    n=len(cells)
    pls=[]
    for o in OR:
        for dx in range(-3,50):
            for dy in range(-3,50):
                cc=[(x+dx,y+dy) for x,y in o]
                if all(c in idx for c in cc):
                    pls.append(tuple(idx[c] for c in cc))
    pls=list(set(pls))
    cover=[[] for _ in range(n)]
    for i,p in enumerate(pls):
        for c in p: cover[c].append(i)
    occ=[False]*n; used=[False]*len(pls)
    res=[]; holes_left=[holes]; t0=time.time()
    sys.setrecursionlimit(100000)
    def go(left):
        if time.time()-t0>timelimit: raise TimeoutError
        if left==0: return holes_left[0]==0
        bi=-1; bc=10**9
        for c in range(n):
            if not occ[c]:
                cnt=0
                for i in cover[c]:
                    if not used[i]: cnt+=1
                if cnt<bc:
                    bc=cnt; bi=c
                    if bc==0: break
        if bc==0:
            if holes_left[0]>0:
                holes_left[0]-=1; occ[bi]=True
                r=go(left)
                if r: return True
                occ[bi]=False; holes_left[0]+=1
            return False
        opts=[i for i in cover[bi] if not used[i]]
        random.shuffle(opts)
        for i in opts:
            used[i]=True
            for c in pls[i]: occ[c]=True
            res.append(i)
            if go(left-1): return True
            res.pop()
            for c in pls[i]: occ[c]=False
            used[i]=False
        if holes_left[0]>0:
            holes_left[0]-=1; occ[bi]=True
            r=go(left)
            if r: return True
            occ[bi]=False; holes_left[0]+=1
        return False
    try:
        ok=go((n-holes)//7)
    except TimeoutError:
        return None
    if ok: return [pls[i] for i in res]
    return False

def region(W,H,ox=0,oy=0):
    return [(x+ox,y+oy) for y in range(H) for x in range(W)]
if __name__=='__main__':
    for (W,H) in [(5,47),(47,5),(5,12),(12,5),(5,19),(19,5),(5,26),(26,5),(5,33),(33,5),(5,40),(40,5),(5,5)]:
        r=solve(region(W,H),4 if (W*H-4)%7==0 else 4,timelimit=8.0)
        print(W,H, r if r is None else ('OK' if r else 'no'), flush=True)
