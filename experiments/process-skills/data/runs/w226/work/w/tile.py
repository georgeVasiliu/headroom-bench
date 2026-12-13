import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set()
cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def tileable(W,H,nodes_cap=3000000):
    # placements per cell
    place={}
    for s in shapes:
        w=max(x for x,y in s); h=max(y for x,y in s)
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                cells=frozenset((x+dx,y+dy) for x,y in s)
                m=0
                for x,y in cells: m|=1<<(y*W+x)
                for x,y in cells: place.setdefault(y*W+x,[]).append(m)
    full=(1<<(W*H))-1
    cnt=[0]
    sol=[]
    def dfs(mask):
        if mask==full: return True
        cnt[0]+=1
        if cnt[0]>nodes_cap: raise RuntimeError
        # first empty
        inv=(~mask)&full
        i=(inv&-inv).bit_length()-1
        for m in place.get(i,()):
            if m&mask==0:
                sol.append(m)
                if dfs(mask|m): return True
                sol.pop()
        return False
    try:
        r=dfs(0)
    except RuntimeError:
        return None,None,cnt[0]
    return r,list(sol),cnt[0]
if __name__=='__main__':
    res=[]
    for W in range(1,15):
        for H in range(1,15):
            if (W*H)%7: continue
            r,sol,c=tileable(W,H,200000)
            if r: res.append((W,H))
    print(res)
