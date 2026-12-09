import sys, time
PIECE=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def strip_dp(h,W,verbose=False):
    # cells: i = col*h + row ; strip = W cols x h rows
    total=W*h
    place_by_min={}
    K=0
    for s in shapes:
        mh=max(c[1] for c in s); mw=max(c[0] for c in s)
        for c0 in range(W-mw):
            for r0 in range(h-mh):
                idx=sorted((c0+dx)*h + (r0+dy) for (dx,dy) in s)
                m=idx[0]
                off=[x-m for x in idx]
                K=max(K,off[-1]+1)
                mask=0
                for o in off: mask|=1<<o
                place_by_min.setdefault(m,[]).append((mask,tuple(idx)))
    t0=time.time()
    states={0:0}
    pars=[]
    for i in range(total):
        pl=place_by_min.get(i,())
        nxt={}
        par={}
        for state,val in states.items():
            ns=state>>1
            old=nxt.get(ns)
            if old is None or old<val:
                nxt[ns]=val; par[ns]=(state,-1)
            if not (state&1):
                for k,(mask,idx) in enumerate(pl):
                    if mask&state==0:
                        ns2=(state|mask)>>1
                        old=nxt.get(ns2)
                        if old is None or old<val+1:
                            nxt[ns2]=val+1; par[ns2]=(state,k)
        pars.append((par,pl))
        states=nxt
        if verbose and i%20==0: print(i,len(states),'%.1fs'%(time.time()-t0),flush=True)
    bestv=max(states.values())
    beststate=max(states,key=lambda s:states[s])
    # reconstruct
    chosen=[]
    st=beststate
    for i in range(total-1,-1,-1):
        par,pl=pars[i]
        prev,k=par[st]
        if k>=0: chosen.append(pl[k][1])
        st=prev
    chosen.reverse()
    return bestv,chosen,K

if __name__=='__main__':
    h=int(sys.argv[1]); W=int(sys.argv[2]); verbose=len(sys.argv)>3
    v,ch,K=strip_dp(h,W,verbose)
    print('h',h,'W',W,'K',K,'max pieces',v,'cells',W*h,'holes',W*h-7*v,flush=True)
    with open('strip_%d.txt'%h,'w') as f:
        for idx in ch:
            f.write(' '.join('%d %d'%(i//h,i%h) for i in idx)+'\n')
