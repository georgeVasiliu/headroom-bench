P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print("num shapes",len(shapes))
for s in shapes: print(s)
# invariants: for each k and each linear form, counts vector
def vec(s,k,a,b):
    v=[0]*k
    for x,y in s: v[(a*x+b*y)%k]+=1
    return tuple(v)
for k in range(2,13):
  for (a,b) in [(1,0),(0,1),(1,1),(1,-1),(2,1),(1,2),(3,1),(1,3)]:
    vs=set(vec(s,k,a,b) for s in shapes)
    if len(vs)==1:
        print("INVARIANT k=%d form (%d,%d): %s"%(k,a,b,vs))
