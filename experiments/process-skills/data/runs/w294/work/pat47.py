import sys
exec(open('getpat.py').read().split('print(rec()')[0])
# sol & plcs are for 7x14 torus; cells index
# reconstruct piece cell lists in torus coords
pcs=[]
for pi in sol:
    pcs.append([cells[ci] for ci in plcs[pi]])
# build infinite tiling: for each piece, its cells mod (7,14); replicate
def count_inside(ox,oy,R=47):
    # place piece copies: for each base piece, for each period offset
    seen=set(); pieces=[]
    for pc in pcs:
        for i in range(-1,6):
            for j in range(-1,5):
                sh=[(x+7*i,y+14*j) for (x,y) in pc]
                t=tuple(sorted(sh))
                if t in seen: continue
                seen.add(t)
                if all(ox<=x<ox+R and oy<=y<oy+R for x,y in sh):
                    pieces.append(sh)
    return pieces
best=(0,None)
for ox in range(0,7):
    for oy in range(0,14):
        p=count_inside(ox,oy)
        if len(p)>best[0]: best=(len(p),(ox,oy))
print("best translation",best[0],best[1])
