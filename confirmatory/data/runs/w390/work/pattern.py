import json,random
pieces=json.load(open('/work/torus714.json'))  # 14 pieces, each 7 cells (x,y) with 0<=x<7,0<=y<14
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
    pcs=[[(c[1],c[0]) if swap else (c[0],c[1]) for c in pc] for pc in pieces]
    for ox in range(0,20):
        for oy in range(0,20):
            for kk in range(8):
                used=set(); placed=[]
                for s in pcs:
                    ss=sym(s,kk)
                    pl=[(x+ox,y+oy) for (x,y) in ss]
                    if all(0<=x<N and 0<=y<N for (x,y) in pl) and not (set(pl)&used):
                        used|=set(pl); placed.append(pl)
                if len(placed)>best:
                    best=len(placed); bestplaced=placed
print("best fully-inside pieces:",best,"of",47*47/7)
json.dump(bestplaced,open('/work/pattern_best.json','w'))
