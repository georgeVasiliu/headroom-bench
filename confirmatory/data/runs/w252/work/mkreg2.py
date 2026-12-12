import sys
W=H=47
b=int(sys.argv[1]); ox=int(sys.argv[2]); oy=int(sys.argv[3])
tor=[list(map(int,l.split())) for l in open('sol_14x7_0.txt') if l.strip()]
tor=[[(l[2*i],l[2*i+1]) for i in range(7)] for l in tor]
fixed=[]
for i in range(-2,6):
    for j in range(-2,10):
        for p in tor:
            cs=[(x+14*i+ox,y+7*j+oy) for x,y in p]
            if all(x<W-b and y<H-b for x,y in cs): fixed.append(cs)
seen=set()
for cs in fixed:
    for c in cs: seen.add(c)
left=[(x,y) for y in range(H) for x in range(W) if (x,y) not in seen]
with open('mask%d_%d_%d.txt'%(b,ox,oy),'w') as f:
    f.write("%d %d %d\n"%(W,H,len(left)))
    for x,y in left: f.write("%d %d\n"%(x,y))
with open('fixed%d_%d_%d.txt'%(b,ox,oy),'w') as f:
    for cs in fixed: f.write(' '.join('%d %d'%c for c in cs)+'\n')
print("b",b,"ox",ox,"oy",oy,"fixed",len(fixed),"left",len(left),"leftmod7",len(left)%7)
