import sys
from functools import lru_cache

P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    s=set()
    cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        for refl in (False,True):
            q=[(-x,y) for x,y in cur] if refl else cur[:]
            mx=min(c[0] for c in q); my=min(c[1] for c in q)
            s.add(tuple(sorted((x-mx,y-my) for x,y in q)))
    return sorted(s)
OR=orients()

def solve(W,H,holes=0,timelimit=10**9):
    import time
    t0=time.time()
    N=W*H
    placements=[]  # list of frozenset/bitmask
    for o in OR:
        w=max(c[0] for c in o); h=max(c[1] for c in o)
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                mask=0
                for (x,y) in o:
                    mask|=1<<((dy+y)*W+dx+x)
                placements.append(mask)
    # by cell
    bycell=[[] for _ in range(N)]
    for m in placements:
        for i in range(N):
            if m>>i&1: bycell[i].append(m)
    full=(1<<N)-1
    best=[-1,None]
    sol=[]
    nodes=[0]
    def dfs(used,cnt,hl):
        nodes[0]+=1
        if time.time()-t0>timelimit: raise TimeoutError
        rem=N-bin(used).count('1')
        if cnt+rem//7<=best[0]: return
        if used==full or (rem<=hl):
            if cnt>best[0]:
                best[0]=cnt; best[1]=list(sol)
            return
        # first empty cell
        i=0
        while used>>i&1: i+=1
        for m in bycell[i]:
            if m&used==0:
                sol.append(m)
                dfs(used|m,cnt+1,hl)
                sol.pop()
        if hl>0:
            dfs(used|(1<<i),cnt,hl-1)
    try:
        dfs(0,0,holes)
    except TimeoutError:
        return best[0],None,nodes[0]
    return best[0],best[1],nodes[0]

if __name__=='__main__':
    for (W,H) in [(7,4),(4,7),(7,7),(5,7),(7,5),(5,5),(6,7),(7,6),(7,3),(3,7),(7,2),(2,7),(7,1),(7,14),(14,7)]:
        b,_,n=solve(W,H,0,20)
        print(W,H,b,'of',(W*H)//7,'nodes',n)
