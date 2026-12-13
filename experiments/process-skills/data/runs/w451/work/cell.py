import itertools, random, sys
# cells (y,z) in Z8 x Z9 ; X_c subset of Z7
NY,NZ=8,9
cells=[(y,z) for y in range(NY) for z in range(NZ)]
idx={c:i for i,c in enumerate(cells)}
def nbrs(c):
    y,z=c
    return [((y+1)%NY,z),((y-1)%NY,z),(y,(z+1)%NZ),(y,(z-1)%NZ)]
# ends: for a subset X of Z7 (as sorted list), runs; ends multiset
def runs_of(X):
    Xs=set(X)
    if len(Xs)==7: return None
    runs=[]
    used=set()
    for x in sorted(Xs):
        if x in used: continue
        if (x-1)%7 in Xs and (x-1)%7 not in used: continue
        # start of run
        r=[x]; used.add(x); cur=x
        while (cur+1)%7 in Xs and (cur+1)%7 not in used:
            cur=(cur+1)%7; r.append(cur); used.add(cur)
        runs.append(r)
    return runs
subs=[frozenset(c) for c in itertools.combinations(range(7),4)]
valid=[]
for X in subs:
    r=runs_of(X)
    if r is None: continue
    if len(r)!=2: continue
    ends=[]
    for run in r:
        if len(run)==1: ends+= [run[0],run[0]]
        else: ends += [run[0],run[-1]]
    valid.append((X,ends))
print("num 4-subsets with 2 runs:",len(valid))
for X,e in valid: print(sorted(X),e)
