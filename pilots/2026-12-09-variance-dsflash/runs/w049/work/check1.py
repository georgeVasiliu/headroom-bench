import pickle
trip=list(pickle.load(open('/work/trip.pkl','rb')))
N=23
V=N*N
tbv=[[] for _ in range(V)]
for i,t in enumerate(trip):
    ids=[x*N+y for x,y in t]
    for v in ids: tbv[v].append(i)
tri=[tuple(x*N+y for x,y in t) for t in trip]
sel=set()
for l in open('/work/ls_best.txt'):
    a,b=map(int,l.split()); sel.add(a*N+b)
selb=[0]*V
for v in sel: selb[v]=1
tc=[0]*len(tri)
for t in tri:
    tc[t[0]] if False else None
for i,t in enumerate(tri):
    tc[i]=sum(selb[v] for v in t)
c2=[0]*V
for i,t in enumerate(tri):
    if tc[i]==2:
        for v in t:
            if not selb[v]: c2[v]+=1
print('size',len(sel),'maxc2',max(c2),'num c2=1',sum(1 for v in range(V) if not selb[v] and c2[v]==1),'num c2=2',sum(1 for v in range(V) if not selb[v] and c2[v]==2))
# For each selected v, remove, then compute free set and greedy add all (deterministic: all free points can be added in any order; adding may create new conflicts but free points are those with c2=0 after removal; adding one can make another blocked, so order matters. Try a few orders/random)
import random
bestgain=-99;bestrem=None
for v in list(sel):
    # remove v
    selb[v]=0
    # recompute c2 after removal by scratch (fast enough 529*)
    tcn=[0]*len(tri)
    for i,t in enumerate(tri):
        tcn[i]=selb[t[0]]+selb[t[1]]+selb[t[2]]
    c2n=[0]*V
    for i,t in enumerate(tri):
        if tcn[i]==2:
            for u in t:
                if not selb[u]: c2n[u]+=1
    free=[u for u in range(V) if not selb[u] and c2n[u]==0]
    # try greedy in random orders, track max adds
    maxadd=0
    for trial in range(20):
        random.shuffle(free)
        added=0
        # simulate simply using c2n and adding; need update. Recompute? use local dict
        # we'll just use exact add update arrays
        s2=selb[:]; tc2=tcn[:]; cc=c2n[:]
        for u in free:
            if not s2[u] and cc[u]==0:
                s2[u]=1; added+=1
                for ti in tbv[u]:
                    old=tc2[ti]
                    if old==1:
                        tc2[ti]=2
                        for w in tri[ti]:
                            if w!=u and not s2[w]: cc[w]+=1
                    elif old==0:
                        tc2[ti]=1
        if added>maxadd: maxadd=added
    gain=maxadd-1
    if gain>bestgain:
        bestgain=gain;bestrem=v
        print('v',v//N,v%N,'gain',gain,'adds',maxadd)
    selb[v]=1
print('bestgain',bestgain,'rem',bestrem)
