P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
for s in sorted(shapes):
    A=[(x//2,y//2) for x,y in s if x%2==0 and y%2==0]
    B=[(x//2,y//2) for x,y in s if x%2==0 and y%2==1]
    C=[(x//2,y//2) for x,y in s if x%2==1 and y%2==1]
    D=[(x//2,y//2) for x,y in s if x%2==1 and y%2==0]
    # normalize by min A
    mx=min(a for a,b in A); my=min(b for a,b in A)
    f=lambda L:[(a-mx,b-my) for a,b in L]
    print("shape",s)
    print("  A",sorted(f(A))," B",sorted(f(B))," C",sorted(f(C))," D",sorted(f(D)))
