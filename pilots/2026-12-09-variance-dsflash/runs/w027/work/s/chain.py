import itertools,sys
X,Y=7,8
V=[(x,y) for y in range(Y) for x in range(X)]
def nbrs(p):
    x,y=p
    return [((x+1)%X,y),((x-1)%X,y),(x,(y+1)%Y),(x,(y-1)%Y)]
NS={p:nbrs(p) for p in V}
rows={0:[0,1,2],1:[2,3,4,5],2:[5,6,0],3:[0,1,2,3],4:[3,4,5],5:[5,6,0,1],6:[1,2,3],7:[3,4,5,6]}
P=frozenset((x,y) for y,xs in rows.items() for x in xs)
def ispath(S):
    """return (ok, endpoints) if G[S] is a single path else (False,None)"""
    S=set(S)
    deg={}
    for p in S:
        d=[q for q in NS[p] if q in S]
        deg[p]=len(d)
        if len(d)>2: return (False,None)
    # connected & acyclic: single path iff connected, exactly 2 deg-1 or (1 vertex)
    start=None; ends=[p for p in S if deg[p]<=1]
    if len(S)==1: return (True,list(S)*2)
    if len(ends)!=2: return (False,None)
    # connectivity
    seen={ends[0]};st=[ends[0]]
    while st:
        u=st.pop()
        for q in NS[u]:
            if q in S and q not in seen: seen.add(q);st.append(q)
    if len(seen)!=len(S): return (False,None)
    # ensure acyclic: edges = |S|-1
    e=sum(deg.values())//2
    if e!=len(S)-1: return (False,None)
    return (True,ends)
print('P path?',ispath(P))
B=frozenset(set(V)-set(P))
print('B path?',ispath(B))
sols=[]
for c in P:
    for v in B:
        S=(set(B)-{v})|{c}
        ok,ends=ispath(S)
        if ok and c in ends:
            sols.append((c,v,frozenset(S),ends))
print('links from P:',len(sols))
for s in sols[:5]: print(s[0],s[1],s[3],len(s[2]))
