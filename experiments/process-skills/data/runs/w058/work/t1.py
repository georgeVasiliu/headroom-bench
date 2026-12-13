import region,sys
tests=[('3x8@44,0',[(x,y) for y in range(0,8) for x in range(44,47)],3),
       ('47x7@0,40',[(x,y) for y in range(40,47) for x in range(47)],41),
       ('47x8@0,0',[(x,y) for y in range(0,8) for x in range(47)],47)]
for name,cells,tgt in tests:
    ev=sum(1 for c in cells if ((c[0]+c[1])&1)==0)
    print(name,'cells',len(cells),'even',ev,'tgt',tgt,flush=True)
    b,cs,nodes,dt=region.solve_region(cells,tl=20,nodes_limit=1500000,verbose=False)
    print('  ->',b,'nodes',nodes,'%.2fs'%dt,flush=True)
