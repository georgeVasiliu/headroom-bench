import sys
sys.setrecursionlimit(100000)
X,Y=7,8
V=[(x,y) for y in range(Y) for x in range(X)]
def nb(p):
    x,y=p
    return [((x+1)%X,y),((x-1)%X,y),(x,(y+1)%Y),(x,(y-1)%Y)]
NS={p:nb(p) for p in V}
VS=set(V)
rows={0:[0,1,2],1:[2,3,4,5],2:[5,6,0],3:[0,1,2,3],4:[3,4,5],5:[5,6,0,1],6:[1,2,3],7:[3,4,5,6]}
P=frozenset((x,y) for y,xs in rows.items() for x in xs)
def longest_from(S,start):
    """longest induced path in G[S] with 'start' as an endpoint; returns list"""
    S=set(S)
    best=[]
    cnt={p:0 for p in S}
    path=[]
    def dfs(v):
        nonlocal best
        path.append(v)
        if len(path)>len(best): best=path[:]
        free=sum(1 for u in S if cnt[u]==0 and u not in pathset)
        for u in NS[v]:
            if u in S and u not in pathset and cnt[u]==1:
                # add
                pathset.add(u)
                for w in NS[u]:
                    if w in S: cnt[w]+=1
                dfs(u)
                for w in NS[u]:
                    if w in S: cnt[w]-=1
                pathset.discard(u)
        path.pop()
    pathset={start}
    for w in NS[start]:
        if w in S: cnt[w]+=1
    dfs(start)
    return best
cur=P
layers=[P]
entry=None
for step in range(8):
    ends=[e for e in cur if sum(1 for q in NS[e] if q in cur)==1]
    # choose exit endpoint: prefer one not equal to entry
    if entry is None:
        c=sorted(ends)[0]
    else:
        c=[e for e in ends if e!=entry][0]
    S=(VS-cur)|{c}
    best=longest_from(S,c)
    print(step,'c',c,'len',len(best),'end',best[-1])
    layers.append(frozenset(best))
    entry=c; cur=frozenset(best)
print('total',sum(len(L) for L in layers))
