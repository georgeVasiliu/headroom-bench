P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
vecs={}
for s in shapes:
    for px in (0,1):
        for py in (0,1):
            cnt=[0,0,0,0] # index = 2*(x%2)+(y%2)? let's use A=(0,0),B=(0,1),C=(1,1),D=(1,0)
            for x,y in s:
                X=(x+px)%2; Y=(y+py)%2
                idx={(0,0):0,(0,1):1,(1,1):2,(1,0):3}[(X,Y)]
                cnt[idx]+=1
            vecs[tuple(cnt)]=vecs.get(tuple(cnt),0)+1
for v in sorted(vecs): print(v, "count(shapes*parities)",vecs[v])
# capacities: A=(even,even), B=(even,odd), C=(odd,odd), D=(odd,even)
NX=[0,0,0,0]
import itertools
cap=[0,0,0,0]
for x in range(47):
    for y in range(47):
        idx={(0,0):0,(0,1):1,(1,1):2,(1,0):3}[(x%2,y%2)]
        cap[idx]+=1
print("cap",cap)
# max pieces via LP bound: each piece uses total 7 and satisfies componentwise.
# brute force: choose counts of each vector type greedily by LP over integers with 4 constraints
V=list(vecs.keys())
print("num distinct vectors",len(V))
