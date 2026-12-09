import pickle, random, time, sys
trip=list(pickle.load(open('/work/trip.pkl','rb')))
N=23
tri_by_v=[[] for _ in range(N*N)]
for t in trip:
    ids=[x*N+y for x,y in t]
    for v in ids:
        tri_by_v[v].append(ids)
best=0;bestS=None
random.seed(1)
t0=time.time()
for it in range(20000):
    order=list(range(N*N)); random.shuffle(order)
    sel=[False]*(N*N)
    cnt=0
    for v in order:
        ok=True
        for ids in tri_by_v[v]:
            a,b,c=ids
            if a!=v and sel[a] and ((b==v and sel[c]) or (c==v and sel[b]) or (a!=v and b!=v and c!=v and False)): pass
        # simpler check: count selected among other two for each triple
        for ids in tri_by_v[v]:
            s=0
            for u in ids:
                if u!=v and sel[u]: s+=1
            if s>=2: ok=False;break
        if ok:
            sel[v]=True;cnt+=1
    if cnt>best:
        best=cnt;bestS=[i for i in range(N*N) if sel[i]]
        print('it',it,'best',best)
        open('/work/greedy_best.txt','w').write('\n'.join(f'{i//N} {i%N}' for i in bestS)+'\n')
print('final',best, time.time()-t0)
