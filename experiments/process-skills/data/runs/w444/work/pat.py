import itertools
D=(7,8,9)
def walk(moves, maxlen=504):
    pos={}
    cur=[0,0,0]
    path=[]
    pos[tuple(cur)]=0
    path.append(tuple(cur))
    i=0
    while len(path)<maxlen:
        m=moves[i%len(moves)]; i+=1
        ax=m//2; d=1 if m%2==0 else -1
        nxt=list(cur); nxt[ax]=(nxt[ax]+d)%D[ax]; nxt=tuple(nxt)
        if nxt in pos: break
        # check chords: neighbors of nxt that are in pos must be only cur
        ok=True
        for a in range(3):
            for dd in (1,-1):
                w=list(nxt); w[a]=(w[a]+dd)%D[a]; w=tuple(w)
                if w in pos and w!=tuple(cur): ok=False
        if not ok: break
        pos[nxt]=len(path); path.append(nxt); cur=list(nxt)
    return path
best=None
for L in range(1,5):
    for moves in itertools.product(range(6),repeat=L):
        p=walk(list(moves))
        if best is None or len(p)>len(best[0]): best=(p,moves)
print("best len",len(best[0]),"moves",best[1])
# also print top few distinct lengths
res=[]
for L in range(1,5):
    for moves in itertools.product(range(6),repeat=L):
        p=walk(list(moves))
        res.append((len(p),moves))
res.sort(reverse=True)
print(res[:15])
open('/tmp/pat.txt','w').write("\n".join("%d %d %d"%v for v in best[0]))
