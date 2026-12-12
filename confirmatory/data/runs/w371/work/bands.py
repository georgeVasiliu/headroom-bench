import json
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
def orients():
    s=set(); cur=P[:]
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for x,y in cur]))
    return [list(o) for o in s]
O=orients()
TP=[[(0, 0), (0, 6), (1, 6), (2, 0), (2, 4), (2, 5), (2, 6)],
[(1, 0), (1, 1), (1, 2), (1, 3), (2, 1), (3, 0), (3, 1)],
[(0, 5), (1, 4), (1, 5), (13, 0), (13, 4), (13, 5), (13, 6)],
[(0, 1), (0, 2), (0, 3), (0, 4), (12, 3), (12, 4), (13, 3)],
[(2, 2), (2, 3), (3, 2), (4, 0), (4, 1), (4, 2), (4, 3)],
[(3, 3), (3, 4), (3, 5), (3, 6), (4, 4), (5, 3), (5, 4)],
[(4, 5), (4, 6), (5, 5), (6, 3), (6, 4), (6, 5), (6, 6)],
[(5, 0), (5, 1), (5, 2), (5, 6), (6, 0), (7, 0), (7, 6)],
[(6, 1), (6, 2), (7, 1), (8, 0), (8, 1), (8, 2), (8, 6)],
[(7, 2), (7, 3), (7, 4), (7, 5), (8, 3), (9, 2), (9, 3)],
[(8, 4), (8, 5), (9, 4), (10, 2), (10, 3), (10, 4), (10, 5)],
[(11, 1), (11, 2), (11, 3), (11, 4), (12, 2), (13, 1), (13, 2)],
[(9, 0), (9, 1), (9, 5), (9, 6), (10, 6), (11, 5), (11, 6)],
[(10, 0), (10, 1), (11, 0), (12, 0), (12, 1), (12, 5), (12, 6)]]
found=[]
for tp in TP:
    ts=set(tp); f=None
    for o in O:
        for tx in range(14):
            for ty in range(7):
                if {((x+tx)%14,(y+ty)%7) for x,y in o}==ts: f=(o,(tx,ty));break
            if f:break
        if f:break
    found.append(f)
N=47
pattern=set()
for o,(tx,ty) in found:
    for a in range(-6,7):
        for b in range(-12,13):
            pattern.add(tuple(sorted((x+tx+14*a, y+ty+7*b) for x,y in o)))
pattern=[list(p) for p in pattern]
print('pattern pieces',len(pattern))
variants=[]
for m in (0,1):
    for dx in range(14):
        for dy in range(7):
            ps=[]
            for p in pattern:
                q=[((-x if m else x)+dx, y+dy) for x,y in p]
                if all(0<=x<N and 0<=y<N for x,y in q):
                    ps.append(q)
            # dedupe
            d={}
            for q in ps: d[tuple(sorted(q))]=q
            ps=list(d.values())
            ys=[(min(y for x,y in q), max(y for x,y in q)) for q in ps]
            variants.append((m,dx,dy,ps,ys))
print('variants',len(variants))
# prefix counts: A[v][s] = pieces with maxy<=s ; B[v][s]= pieces with miny>s
A=[];B=[]
for (m,dx,dy,ps,ys) in variants:
    a=[0]*(N+1); b=[0]*(N+1)
    for (lo,hi) in ys: a[hi]+=1; b[lo]+=1
    for s in range(1,N): a[s]+=a[s-1]
    for s in range(N-2,-1,-1): b[s]+=b[s+1]
    A.append(a); B.append(b)
V=len(variants)
best=(0,None)
for s in range(N-1):
    va=max(range(V),key=lambda i:A[i][s])
    vb=max(range(V),key=lambda i:B[i][s+1])
    t=A[va][s]+B[vb][s+1]
    if t>best[0]: best=(t,(s,va,vb))
print('best 2-phase',best[0],'split',best[1][0])
# 3-phase DP
best3=(0,None)
# for each middle band [s1+1..s2]
M=[[0]*(N+1) for _ in range(V)]
for i,(m,dx,dy,ps,ys) in enumerate(variants):
    for s1 in range(N):
        c=0
        row=M[i]
        for s2 in range(s1,N):
            c+=sum(1 for (lo,hi) in ys if lo>s1 and hi==s2)
            row[s2]=c
# dp over s1,s2
bestA=[0]*N
for s1 in range(N):
    bestA[s1]=max(A[i][s1] for i in range(V))
best3=(0,None)
for s1 in range(N):
    for s2 in range(s1+1,N):
        vbest=max(range(V),key=lambda i:M[i][s2] if False else 0)
        # middle pieces with lo>s1 and hi<=s2
        midbest=0;vmid=0
        for i in range(V):
            c=0
            for (lo,hi) in variants[i][4]:
                if lo>s1 and hi<=s2: c+=1
            if c>midbest: midbest=c;vmid=i
        vb=max(range(V),key=lambda i:B[i][s2+1])
        t=bestA[s1]+midbest+B[vb][s2+1]
        if t>best3[0]: best3=(t,(s1,s2,vmid,vb))
print('best 3-phase',best3[0],best3[1])
