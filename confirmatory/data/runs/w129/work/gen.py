import pickle
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
pl=[]
for s in shapes:
    w=max(p[0] for p in s)+1; h=max(p[1] for p in s)+1
    for tx in range(N-w+1):
        for ty in range(N-h+1):
            pl.append([(tx+x)*N+(ty+y) for (x,y) in s])
print("placements",len(pl))
pickle.dump(pl,open('pl.pkl','wb'))
