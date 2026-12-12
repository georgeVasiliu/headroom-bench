P=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print(len(shapes))
# search for mod-m colorings w(x,y)=a*x+b*y+c mod m invariant
for m in [2,3,4,5,7]:
    for a in range(m):
        for b in range(m):
            vals=set()
            for s in shapes:
                vals.add(sum(a*x+b*y for x,y in s)%m)
            if len(vals)==1:
                print("mod",m,"a",a,"b",b,"val",vals)
