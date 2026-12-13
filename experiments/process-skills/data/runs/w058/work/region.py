import sys, random, time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
SH=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    SH.add(norm(cur)); SH.add(norm([(-x,y) for (x,y) in cur]))
SH=sorted(SH)

def solve_region(cells, nodes_limit=2000000, tl=30, seed=0, target=None, verbose=True):
    rnd=random.Random(seed)
    idx={c:i for i,c in enumerate(cells)}
    n=len(cells)
    even=0
    for c,i in idx.items():
        if ((c[0]+c[1])&1)==0: even|=1<<i
    pls=[]
    for s in SH:
        mw=max(c[0] for c in s)+1; mh=max(c[1] for c in s)+1
        xs=[c[0] for c in cells]; ys=[c[1] for c in cells]
        for ty in range(min(ys), max(ys)-mh+2):
            for tx in range(min(xs), max(xs)-mw+2):
                cs=[(tx+c[0],ty+c[1]) for c in s]
                if all(c in idx for c in cs):
                    m=0
                    for c in cs: m|=1<<idx[c]
                    pls.append((m,cs))
    bycell=[[] for _ in range(n)]
    for pi,(m,cs) in enumerate(pls):
        for c in cs: bycell[idx[c]].append(pi)
    t0=time.time()
    best=[0,None]
    nodes=[0]
    skipbudget=[1]
    def rec(covered, cur_list, skipped):
        nodes[0]+=1
        if nodes[0]>nodes_limit or (nodes[0]&1023)==0 and time.time()-t0>tl: raise TimeoutError
        unc=even & ~covered
        if unc==0:
            k=len(cur_list)
            if k>best[0]:
                best[0]=k; best[1]=list(cur_list)
                if verbose: print('  best',k,'nodes',nodes[0],flush=True)
            return
        # MRV over uncovered even cells
        bestc=-1; bestopts=None
        u=unc
        while u:
            low=u & -u; i=low.bit_length()-1; u^=low
            opts=[pi for pi in bycell[i] if not (pls[pi][0] & covered)]
            if bestopts is None or len(opts)<len(bestopts):
                bestc=i; bestopts=opts
                if len(opts)<=1: break
        for pi in bestopts:
            m=pls[pi][0]
            cur_list.append(pls[pi][1])
            rec(covered|m,cur_list,skipped)
            cur_list.pop()
        if skipped==0 and bestopts is not None:
            rec(covered|(1<<bestc),cur_list,1)
    try:
        rec(0,[],0)
    except TimeoutError:
        pass
    return best[0],best[1],nodes[0],time.time()-t0

if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='border44':
        cells=[(x,y) for y in range(47) for x in range(47) if x>=44 or y>=44]
    elif mode=='border40':
        cells=[(x,y) for y in range(47) for x in range(47) if x>=40 or y>=40]
    elif mode=='full':
        cells=[(x,y) for y in range(47) for x in range(47)]
    else:
        w,h=map(int,mode.split('x')); cells=[(x,y) for y in range(h) for x in range(w)]
    ev=sum(1 for c in cells if ((c[0]+c[1])&1)==0)
    print('cells',len(cells),'even',ev,'target',ev//4,flush=True)
    tl=float(sys.argv[2]) if len(sys.argv)>2 else 30
    nl=int(sys.argv[3]) if len(sys.argv)>3 else 3000000
    b,cs,nodes,dt=solve_region(cells,tl=tl,nodes_limit=nl)
    print('best',b,'nodes',nodes,'time',round(dt,2))
    if cs:
        with open('reg_sol.txt','w') as f:
            for pl in cs: f.write(' '.join('%d %d'%c for c in pl)+'\n')
