import json,sys
N=47
d=int(sys.argv[1])
placed=[list(map(tuple,pc)) for pc in json.load(open('pattern_valid.json'))]
kept=[pc for pc in placed if all(d<=x<N-d and d<=y<N-d for x,y in pc)]
cov=set()
for pc in kept: cov.update(pc)
R=[(x,y) for y in range(N) for x in range(N) if (x,y) not in cov]
with open(f'region_d{d}.txt','w') as f:
    f.write(str(len(R))+'\n')
    for x,y in R: f.write(f'{x} {y}\n')
with open(f'kept_d{d}.json','w') as f: json.dump(kept,f)
print('d',d,'kept',len(kept),'R',len(R),'need',(len(R)-4)//7)
