import sys
sys.setrecursionlimit(10000)
X,Y=7,8
V=[(x,y) for y in range(Y) for x in range(X)]
def nbrs(p):
    x,y=p
    return [((x+1)%X,y),((x-1)%X,y),(x,(y+1)%Y),(x,(y-1)%Y)]
NS={p:nbrs(p) for p in V}
VS=set(V)
def ispath(S):
    S=set(S)
    if len(S)==1: return (True,list(S)*2)
    deg={}
    for p in S:
        d=0
        for q in NS[p]:
            if q in S: d+=1
        if d>2: return (False,None)
        deg[p]=d
    ends=[p for p in S if deg[p]==1]
    if len(ends)!=2: return (False,None)
    e=sum(deg.values())//2
    if e!=len(S)-1: return (False,None)
    seen={ends[0]};st=[ends[0]]
    while st:
        u=st.pop()
        for q in NS[u]:
            if q in S and q not in seen: seen.add(q);st.append(q)
    if len(seen)!=len(S): return (False,None)
    return (True,ends)
rows={0:[0,1,2],1:[2,3,4,5],2:[5,6,0],3:[0,1,2,3],4:[3,4,5],5:[5,6,0,1],6:[1,2,3],7:[3,4,5,6]}
P=frozenset((x,y) for y,xs in rows.items() for x in xs)
memo={}
def links(A):
    """for A a path set with endpoints, return dict: crossing point -> list of (A', ends)"""
    if A in memo: return memo[A]
    ok,ends=ispath(A)
    B=VS-set(A)
    out={}
    for c in ends:
        lst=[]
        for v in B:
            S=(B-{v})|{c}
            o2,e2=ispath(S)
            if o2 and c in e2:
                lst.append((frozenset(S),e2))
        out[c]=lst
    memo[A]=out
    return out
found=[]
def dfs(A,entry,depth,acc):
    if found: return
    ok,ends=ispath(A)
    if entry is None:
        # layer 0: exits at either endpoint
        for c in ends:
            for (A2,e2) in links(A)[c]:
                dfs(A2,c,depth+1,acc+[A])
    else:
        if depth==9:
            found.append(acc+[A]);return
        c=[e for e in ends if e!=entry][0]
        for (A2,e2) in links(A)[c]:
            dfs(A2,c,depth+1,acc+[A])
dfs(P,None,1,[])
print('found',len(found))
if found:
    for A in found[0]:
        print(len(A),ispath(A))
