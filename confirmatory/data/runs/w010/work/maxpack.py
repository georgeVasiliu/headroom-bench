import sys,time
sys.setrecursionlimit(100000)
S=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def shapeset(S):
    def norm(cells):
        mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
        return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
    sh=set(); cur=list(S)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        sh.add(norm(cur)); sh.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(sh)
SH=shapeset(S)

def maxpack(W,H,torus=False,tlimit=30):
    k=7
    idx=lambda x,y:y*W+x
    pls=[]
    for s in SH:
        for dy in range(H):
            for dx in range(W):
                cells=[((s[i][0]+dx)%W,(s[i][1]+dy)%H) for i in range(k)]
                if not torus and (max(c[0] for c in cells)>=W or max(c[1] for c in cells)>=H): continue
                if len(set(cells))!=k: continue
                pls.append([idx(x,y) for (x,y) in cells])
    if not torus:
        pls=[]
        for s in SH:
            w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
            for dy in range(H-h+1):
                for dx in range(W-w+1):
                    pls.append([idx(s[i][0]+dx,s[i][1]+dy) for i in range(k)])
    bycell=[[] for _ in range(W*H)]
    for p in pls:
        for c in p: bycell[c].append(p)
    cov=[False]*(W*H)
    best=[0]; bestsol=[[]]
    t0=time.time(); nodes=[0]; aborted=[False]
    unc=[W*H]
    def dfs(cur,sol):
        nodes[0]+=1
        if nodes[0]%20000==0 and time.time()-t0>tlimit: aborted[0]=True
        if aborted[0]: return
        if cur + unc[0]//k <= best[0]: return
        c=-1
        for i in range(W*H):
            if not cov[i]: c=i;break
        if c<0:
            if cur>best[0]: best[0]=cur; bestsol[0]=list(sol)
            return
        # try placements
        for p in bycell[c]:
            if any(cov[q] for q in p): continue
            for q in p: cov[q]=True
            unc[0]-=k; sol.append(p)
            dfs(cur+1,sol)
            sol.pop(); unc[0]+=k
            for q in p: cov[q]=False
            if aborted[0]: return
        # skip cell
        cov[c]=True; unc[0]-=1
        dfs(cur,sol)
        unc[0]+=1; cov[c]=False
    dfs(0,[])
    return best[0],(W*H)//k,nodes[0],aborted[0]

for (W,H,tor) in [(7,4,True),(7,4,False),(7,7,True),(7,8,True),(7,2,True),(14,4,True),(14,7,True),(7,3,True),(7,5,True),(7,6,True),(7,9,True),(7,12,True),(7,7,False),(14,14,True),(14,14,False),(21,7,True)]:
    print(W,H,"torus" if tor else "rect",maxpack(W,H,tor,15),flush=True)
