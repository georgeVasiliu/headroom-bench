import sys,string
exec(open('getpat.py').read())
pcs=[]
for pi in sol:
    pcs.append([cells[ci] for ci in plcs[pi]])
# grid of labels
PW,PH=7,14
lab={}
for i,pc in enumerate(pcs):
    for (x,y) in pc: lab[(x,y)]=i
def L(x,y): return lab[(x%PW,y%PH)]
# extract pieces in a large region
X0,X1,Y0,Y1=-30,80,-30,80
def shapes_list():
    shapes=set()
    cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
    return [list(s) for s in shapes]
SL=shapes_list()
assigned=set()
pieces=[]
for y in range(Y0,Y1):
    for x in range(X0,X1):
        if (x,y) in assigned: continue
        l=L(x,y)
        found=None
        for s in SL:
            for ax in range(x-3,x+1):
                for ay in range(y-4,y+1):
                    cs=[(ax+a,ay+b) for a,b in s]
                    if (x,y) not in cs: continue
                    if all(L(cx,cy)==l for cx,cy in cs) and all(c not in assigned for c in cs):
                        found=cs;break
                if found:break
            if found:break
        if found is None:
            print("FAIL",x,y); sys.exit(1)
        for c in found: assigned.add(c)
        pieces.append(tuple(sorted(found)))
print("total pieces in region",len(pieces))
best=(0,None)
for dx in range(PW):
    for dy in range(PH):
        cnt=0
        for p in pieces:
            if all(dx<=x<dx+47 and dy<=y<dy+47 for x,y in p): cnt+=1
        if cnt>best[0]: best=(cnt,(dx,dy))
print("best",best)
dx,dy=best[1]
sel=[p for p in pieces if all(dx<=x<dx+47 and dy<=y<dy+47 for x,y in p)]
out=[]
for p in sel:
    out.append(' '.join('%d %d'%(x-dx,y-dy) for x,y in p))
open('pattern_sol.txt','w').write('\n'.join(out)+'\n')
print("wrote",len(sel))
