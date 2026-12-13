import sys
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
shapes=set()
cur=P
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    for s in (cur,[(-x,y) for x,y in cur]):
        mx=min(c[0] for c in s); my=min(c[1] for c in s)
        shapes.add(tuple(sorted((x-mx,y-my) for x,y in s)))
print("orientations",len(shapes))
def tile(w,h):
    # returns list of placements covering w x h exactly, or None
    N=w*h
    full=(1<<N)-1
    pls=[]
    for sh in shapes:
        sw=max(c[0] for c in sh)+1; shh=max(c[1] for c in sh)+1
        for dx in range(w-sw+1):
            for dy in range(h-shh+1):
                m=0
                for (x,y) in sh:
                    m|=1<<((y+dy)*w+(x+dx))
                pls.append(m)
    # dedupe
    pls=list(set(pls))
    # index placements by lowest bit cell
    from collections import defaultdict
    bylow=defaultdict(list)
    for m in pls:
        low=(m & -m).bit_length()-1
        bylow[low].append(m)
    # dfs
    sol=[]
    import sys
    sys.setrecursionlimit(10000)
    def dfs(occ,cnt):
        if occ==full:
            return True
        # first empty
        inv=~occ & full
        low=(inv & -inv).bit_length()-1
        for m in bylow.get(low,[]):
            if m & occ==0:
                sol.append(m)
                if dfs(occ|m,cnt+1): return True
                sol.pop()
        return False
    if dfs(0,0):
        return sol
    return None
if __name__=="__main__":
    for h in range(1,13):
        row=[]
        for w in range(1,13):
            if (w*h)%7: row.append('-'); continue
            r=tile(w,h)
            row.append('Y' if r else '.')
        print(h, ' '.join(row))
