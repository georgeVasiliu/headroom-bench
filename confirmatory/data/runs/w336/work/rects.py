import tile, itertools, sys, time
res=[]
for W in range(1,22):
    for H in range(1,22):
        if (W*H)%7 or W*H==0: continue
        if W*H>120: continue
        t=time.time()
        r=tile.solve(W,H)
        res.append((W,H,r is not None,time.time()-t))
for x in res:
    print(x)
