import random
N=23
pts=[(x,y) for x in range(N) for y in range(N)]
idx={p:i for i,p in enumerate(pts)}
edges=set()
for P in pts:
    for Q in pts:
        if P==Q: continue
        if (P[0]-Q[0])%3 or (P[1]-Q[1])%3: continue
        R=((P[0]+2*Q[0])//3,(P[1]+2*Q[1])//3)
        if 0<=R[0]<N and 0<=R[1]<N:
            edges.add(tuple(sorted((idx[P],idx[Q],idx[R]))))
print(len(edges))
E=sorted(edges)
with open('edges.txt','w') as f:
    f.write("%d %d\n"%(len(pts),len(E)))
    for e in E:
        f.write("%d %d %d\n"%e)
# greedy
def greedy(order):
    S=[False]*len(pts)
    cnt={}  # edges covered count
    edges_of=[[] for _ in pts]
    for ei,e in enumerate(E):
        for v in e: edges_of[v].append(ei)
    cover=[0]*len(E)
    sat=set()
    for v in order:
        if S[v]: continue
        # tentative add
        ok=True
        for ei in edges_of[v]:
            if cover[ei]+1>=3 and not any(S[u] for u in E[ei] if u!=v):
                pass
        # simpler: check each edge containing v for other two in S
        bad=False
        for ei in edges_of[v]:
            a,b,c=E[ei]
            o=[u for u in (a,b,c) if u!=v]
            if S[o[0]] and S[o[1]]:
                bad=True;break
        if not bad:
            S[v]=True
            for ei in edges_of[v]: cover[ei]+=1
    return sum(S)
best=0
for t in range(20):
    order=list(range(len(pts))); random.shuffle(order)
    best=max(best,greedy(order))
print("greedy best",best)
