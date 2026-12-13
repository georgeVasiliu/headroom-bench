import json,random,sys,time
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
N=47
pls=set()
for o in O:
    mw=max(x for x,y in o); mh=max(y for x,y in o)
    for dx in range(N-mw):
        for dy in range(N-mh):
            pls.add(tuple(sorted((x+dx,y+dy) for x,y in o)))
pls=[list(p) for p in pls]
bycell={}
for i,p in enumerate(pls):
    for c in p: bycell.setdefault(c,[]).append(i)
base=[[tuple(c) for c in p] for p in json.load(open('per2.json'))]
def fill(occ, rng=None, tries=1):
    free=set((x,y) for x in range(N) for y in range(N))-occ
    added=[]
    while True:
        best=None;bl=10**9
        cands=list(free)
        if rng: rng.shuffle(cands)
        for c in cands:
            l=[]
            for i in bycell.get(c,()):
                if all(x in free for x in pls[i]): l.append(i)
            if len(l)<bl:
                bl=len(l);best=(c,l)
                if bl==0: break
        if bl==0: break
        c,l=best
        i=l[0] if not rng else rng.choice(l)
        p=pls[i]
        for x in p: free.discard(x)
        added.append(p)
    return added
occ=set()
for p in base:
    for c in p: occ.add(c)
added=fill(occ)
print('base',len(base),'added',len(added),'total',len(base)+len(added))
allp=base+added
json.dump(allp,open('sol2.json','w'))
with open('solution.txt','w') as f:
    for p in allp: f.write(' '.join('%d %d'%(x,y) for x,y in p)+'\n')
