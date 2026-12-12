import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
print("num orientations",len(shapes))
for s in shapes: print(s)
def solve(W,H):
    pl=set()
    for s in shapes:
        w=max(a for a,b in s); h=max(b for a,b in s)
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                m=0
                for a,b in s:
                    m|=1<<((dy+b)*W+dx+a)
                pl.add(m)
    pl=list(pl)
    bycell=[[] for _ in range(W*H)]
    for m in pl:
        for i in range(W*H):
            if m>>i&1: bycell[i].append(m)
    full=(1<<(W*H))-1
    sys.setrecursionlimit(10000)
    def dfs(occ):
        if occ==full: return True
        inv=(~occ)&full
        i=(inv&-inv).bit_length()-1
        for m in bycell[i]:
            if m&occ==0:
                if dfs(occ|m): return True
        return False
    return dfs(0),len(pl)
for W in range(1,15):
    for H in range(1,15):
        if W*H%7: continue
        ok,n=solve(W,H)
        print(W,H,W*H//7,ok,n)
        sys.stdout.flush()
