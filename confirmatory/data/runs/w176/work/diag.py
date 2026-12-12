D=(7,8,9)
def run(steps):
    p=(0,0,0); seen={p:0}; path=[p]; t=0
    for i in range(2000):
        d=steps[i%len(steps)]
        q=tuple((p[k]+d[k])%D[k] for k in range(3))
        # check adjacency with all earlier except last
        nb=set()
        for k in range(3):
            for s in (1,-1):
                w=list(q); w[k]=(w[k]+s)%D[k]; nb.add(tuple(w))
        bad=False
        for j,v in enumerate(path):
            if v in nb and j != len(path)-1: bad=True;break
        if q in seen: bad=True
        if bad:
            print("stop at",len(path),"next",q); return len(path)
        p=q; path.append(p); seen[p]=len(path)-1
    print("len",len(path)); return len(path)
for pat in [ [(1,0,0),(0,1,0),(0,0,1)], [(1,0,0),(0,1,0),(0,0,-1)], [(1,0,0),(0,1,0),(0,0,1),(0,1,0)] ]:
    run(pat)
