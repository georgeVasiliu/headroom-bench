P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
for s in sorted(shapes):
    wy=sum((-1)**b for a,b in s); wx=sum((-1)**a for a,b in s)
    print(s, "wy=",wy,"wx=",wx)
# region weights for 47x47
N=47
tot_even=sum(1 for x in range(N) for y in range(N) if (x+y)%2==0)
print("checker even",tot_even)
print("region wx", sum((-1)**x for x in range(N) for y in range(N)))
print("region wy", sum((-1)**y for x in range(N) for y in range(N)))
