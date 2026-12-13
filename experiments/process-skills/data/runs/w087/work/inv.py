PIECE=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(PIECE)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
found=[]
for m in range(2,13):
    for a in range(m):
        for b in range(m):
            if a==0 and b==0: continue
            vecs=set()
            for s in shapes:
                cnt=[0]*m
                for x,y in s: cnt[(a*x+b*y)%m]+=1
                vecs.add(tuple(cnt))
            if len(vecs)==1:
                found.append((m,a,b,vecs.pop()))
for f in found: print(f)
