import sys
sys.setrecursionlimit(100000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return list(s)
O=orients()
def tile(W,H,limit=[2000000]):
    N=W*H
    idx=lambda x,y:((y%H)*W+(x%W))
    placements=set()
    for o in O:
        for dx in range(W):
            for dy in range(H):
                cs=frozenset(idx(x+dx,y+dy) for x,y in o)
                if len(cs)==7:
                    placements.add(cs)
    placements=[sorted(p) for p in placements]
    bycell=[[] for _ in range(N)]
    for pi,p in enumerate(placements):
        for c in p: bycell[c].append(pi)
    covered=[False]*N
    sol=[]
    nodes=[0]
    def rec():
        nodes[0]+=1
        if nodes[0]>limit[0]: raise TimeoutError
        best=-1;bl=99
        for i in range(N):
            if not covered[i]:
                cnt=0
                for p in bycell[i]:
                    if not any(covered[j] for j in placements[p]):
                        cnt+=1
                        if cnt>=bl: break
                if cnt<bl:
                    bl=cnt;best=i
                    if cnt==0: break
        if best==-1: return True
        if bl==0: return False
        for p in bycell[best]:
            ii=placements[p]
            if any(covered[j] for j in ii): continue
            for j in ii: covered[j]=True
            sol.append(p)
            if rec(): return True
            sol.pop()
            for j in ii: covered[j]=False
        return False
    try:
        r=rec()
    except TimeoutError:
        return None,nodes[0]
    return (sol if r else None),nodes[0]
for W,H in [(7,4),(4,7),(7,7),(7,8),(8,7),(7,5),(7,6),(14,7),(14,4),(7,11),(21,7)]:
    s,n=tile(W,H)
    print(W,H,"OK" if s else ("no" if s is None else "timeout"),n, flush=True)
    if s:
        print(s)
        break
