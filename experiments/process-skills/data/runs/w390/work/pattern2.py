import json
pieces=json.load(open('/work/torus714.json'))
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
best=0;bestplaced=None
for swap in (False,True):
    base=[[(c[1],c[0]) if swap else (c[0],c[1]) for c in pc] for pc in pieces]
    P,Q=(14,7) if swap else (7,14)
    plane=[]
    for a in range(-3,12):
        for b in range(-3,8):
            for pc in base:
                plane.append([(x+P*a,y+Q*b) for (x,y) in pc])
    for kk in range(8):
        tplane=[sym(pc,kk) for pc in plane]
        for ox in range(-8,9):
            for oy in range(-8,9):
                placed=[]
                for pc in tplane:
                    pl=[(x+ox,y+oy) for (x,y) in pc]
                    if all(0<=x<N and 0<=y<N for (x,y) in pl): placed.append(pl)
                if len(placed)>best:
                    best=len(placed); bestplaced=placed
print("best fully-inside pieces:",best)
json.dump(bestplaced,open('/work/pattern_best.json','w'))
