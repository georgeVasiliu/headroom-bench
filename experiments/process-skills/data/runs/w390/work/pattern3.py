import json
lifted=json.load(open('/work/planepat.json'))
def sym(pc,kind):
    out=[]
    for (x,y) in pc:
        if kind==0: nx,ny=x,y
        elif kind==1: nx,ny=-y,x
        elif kind==2: nx,ny=-x,-y
        elif kind==3: nx,ny=y,-x
        elif kind==4: nx,ny=-x,y
        elif kind==5: nx,ny=x,-y
        elif kind==6: nx,ny=y,x
        else: nx,ny=-y,-x
        out.append((nx,ny))
    return out
N=47
best=0;bestplaced=None;bestcfg=None
for kk in range(8):
    tl=[sym(pc,kk) for pc in lifted]
    # period vectors under transform
    for (P,Q) in [(7,14),(14,7),(7,-14),(14,-7)]:
        plane=[]
        for a in range(-6,14):
            for b in range(-6,14):
                for pc in tl:
                    plane.append([(x+P*a,y+Q*b) for (x,y) in pc])
        for ox in range(-20,21):
            for oy in range(-20,21):
                placed=[]
                for pc in plane:
                    pl=[(x+ox,y+oy) for (x,y) in pc]
                    if all(0<=x<N and 0<=y<N for (x,y) in pl): placed.append(pl)
                if len(placed)>best:
                    best=len(placed);bestplaced=placed;bestcfg=(kk,P,Q,ox,oy)
print("best",best,bestcfg)
json.dump(bestplaced,open('/work/pattern_best.json','w'))
with open('/work/seed.txt','w') as f:
    for pc in bestplaced:
        f.write(' '.join('%d %d'%(x,y) for (x,y) in pc)+'\n')
# sanity verify
occ={}
for pc in bestplaced:
    for c in pc:
        assert c not in occ; occ[c]=1
print("verified",len(bestplaced))
