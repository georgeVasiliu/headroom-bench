import sys
W=H=47
ox=int(sys.argv[1]); oy=int(sys.argv[2])
tor=[list(map(int,l.split())) for l in open('sol_14x7_0.txt') if l.strip()]
tor=[[(l[2*i],l[2*i+1]) for i in range(7)] for l in tor]
fixed=[]
for i in range(-2,5):
    for j in range(-2,9):
        for p in tor:
            cs=[(x+14*i+ox,y+7*j+oy) for x,y in p]
            if all(0<=x<W and 0<=y<H for x,y in cs): fixed.append(cs)
seen=set()
for cs in fixed:
    for c in cs: seen.add(c)
left=[(x,y) for y in range(H) for x in range(W) if (x,y) not in seen]
with open('mask.txt','w') as f:
    f.write("%d %d %d\n"%(W,H,len(left)))
    for x,y in left: f.write("%d %d\n"%(x,y))
with open('fixed.txt','w') as f:
    for cs in fixed:
        f.write(' '.join('%d %d'%c for c in cs)+'\n')
print("fixed",len(fixed),"left",len(left))
# print region as grid
g=[['.' for _ in range(W)] for _ in range(H)]
for x,y in left: g[y][x]='#'
for r in g: print(''.join(r))
