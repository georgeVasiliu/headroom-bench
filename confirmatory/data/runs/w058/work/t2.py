import region
for w in [9,11,13,15,17,19]:
    cells=[(x,y) for y in range(w) for x in range(w)]
    ev=sum(1 for c in cells if ((c[0]+c[1])&1)==0)
    b,cs,nodes,dt=region.solve_region(cells,tl=8,nodes_limit=400000,verbose=False)
    print(w,'even',ev,'tgt',ev//4,'got',b,'nodes',nodes,'%.2fs'%dt,flush=True)
