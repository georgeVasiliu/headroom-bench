import tile, time, sys
res={}
for w in range(4,13):
    for h in range(4,13):
        for (ox,oy) in [(0,0),(1,0),(0,1),(1,1)]:
            ev=sum(1 for y in range(h) for x in range(w) if ((x+ox+y+oy)&1)==0)
            tgt=ev//4
            if w*h//7 < tgt: continue
            b,cells,nodes,dt=tile.solve(w,h,ox,oy,maxtime=8)
            tag='PERFECT' if b==tgt else ('%d/%d'%(b,tgt))
            print(w,h,ox,oy,'even',ev,'best',b,'tgt',tgt,tag,'nodes',nodes,'%.2fs'%dt, flush=True)
