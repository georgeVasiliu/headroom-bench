N=23
pts=[(x,y) for x in range(N) for y in range(N)]
idx={p:i for i,p in enumerate(pts)}
triples=set()
for x in range(N):
    for y in range(N):
        # A=(x,y); C=A+3d
        for dx in range(-N,N+1):
            for dy in range(-N,N+1):
                if dx==0 and dy==0: continue
                cx,cy=x+3*dx,y+3*dy
                if 0<=cx<N and 0<=cy<N:
                    b=(x+dx,y+dy)
                    triples.add(tuple(sorted([idx[(x,y)],idx[b],idx[(cx,cy)]])))
print("num triples",len(triples))
# per point degree
deg=[0]*529
for t in triples:
    for p in t: deg[p]+=1
print("max deg",max(deg),"avg",sum(deg)/529)
