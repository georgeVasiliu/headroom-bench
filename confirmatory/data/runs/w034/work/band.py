import json
N=47
placed=[list(map(tuple,pc)) for pc in json.load(open('pattern_valid.json'))]
for d in range(0,12):
    kept=[]
    for pc in placed:
        if all(d<=x<N-d and d<=y<N-d for x,y in pc): kept.append(pc)
    cov=set()
    for pc in kept: cov.update(pc)
    R=[(x,y) for y in range(N) for x in range(N) if (x,y) not in cov]
    print('d',d,'kept',len(kept),'R area',len(R),'needed pieces',(len(R)-4)//7, 'rem mod7',len(R)%7)
