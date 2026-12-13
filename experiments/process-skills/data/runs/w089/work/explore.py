P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def rots(c):
    out=[]
    cur=list(c)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        out.append(norm(cur)); out.append(norm([(-x,y) for x,y in cur]))
    return out
S=sorted(set(rots(P)))
print(len(S))
for s in S: print(s)
# invariants
for mod in [2,3,4,5,7]:
    print("mod",mod)
    for s in S:
        cnt={}
        for x,y in s:
            k=((x)%mod,(y)%mod)
            cnt[k]=cnt.get(k,0)+1
        print(s, sorted(cnt.items()))
