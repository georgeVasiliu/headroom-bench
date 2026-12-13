import itertools, sys
N=23
pts=[(x,y) for x in range(N) for y in range(N)]
S=set(pts)
edges=[]
for P in pts:
    for Q in pts:
        if P==Q: continue
        sx=P[0]+2*Q[0]; sy=P[1]+2*Q[1]
        if sx%3==0 and sy%3==0:
            R=(sx//3,sy//3)
            if R in S and R!=P and R!=Q:
                edges.append((P,Q,R))
print("hyperedges",len(edges))
# dedupe as frozensets? triples may coincide
tr=set(frozenset(e) for e in edges)
print("distinct triples",len(tr))
