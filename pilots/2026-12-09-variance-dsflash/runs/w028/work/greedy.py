import random
N=23
pts=[(x,y) for x in range(N) for y in range(N)]
idx={p:i for i,p in enumerate(pts)}
edges=[]
for P in pts:
    for Q in pts:
        if P==Q: continue
        sx=P[0]+2*Q[0]; sy=P[1]+2*Q[1]
        if sx%3==0 and sy%3==0:
            R=(sx//3,sy//3)
            if R in idx and R!=P and R!=Q:
                edges.append((idx[P],idx[Q],idx[R]))
best=0
for trial in range(300):
    order=list(range(529)); random.shuffle(order)
    inset=[False]*529
    cnt=[0]*len(edges)
    inc=[[] for _ in range(529)]
    for ei,(a,b,c) in enumerate(edges):
        inc[a].append(ei); inc[b].append(ei); inc[c].append(ei)
    for v in order:
        ok=all(cnt[e]<2 for e in inc[v])
        if ok:
            inset[v]=True
            for e in inc[v]: cnt[e]+=1
    s=sum(inset)
    best=max(best,s)
print("greedy best",best)
