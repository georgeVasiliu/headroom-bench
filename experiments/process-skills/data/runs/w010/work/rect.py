import sys
sys.setrecursionlimit(100000)
S=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(S)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)

def solve(W,H,limit=200000):
    idx=lambda x,y:y*W+x
    cov=[False]*(W*H)
    pls=[]
    for s in shapes:
        w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
        for dy in range(H-h+1):
            for dx in range(W-w+1):
                pls.append([idx(s[i][0]+dx,s[i][1]+dy) for i in range(7)])
    bycell=[[] for _ in range(W*H)]
    for p in pls:
        for c in p: bycell[c].append(p)
    cnt=[0]
    def dfs():
        cnt[0]+=1
        if cnt[0]>limit: return None
        c=-1
        for i in range(W*H):
            if not cov[i]: c=i; break
        if c<0: return []
        for p in bycell[c]:
            if any(cov[q] for q in p): continue
            for q in p: cov[q]=True
            r=dfs()
            if r is not None: return [p]+r
            for q in p: cov[q]=False
            if cnt[0]>limit: return None
        return None
    r=dfs()
    return r,cnt[0]

for (W,H) in [(7,4),(4,7),(7,8),(8,7),(14,4),(4,14),(7,2),(7,3),(7,5),(7,6),(7,7),(7,9),(7,10),(7,11),(7,12),(14,7),(7,14),(21,7),(7,21),(28,7),(7,28),(35,7),(7,35),(42,7),(47,7),(14,14),(21,14),(3,7),(5,7),(6,7)]:
    if (W*H)%7: continue
    r,n=solve(W,H)
    print(W,H,"area",W*H,"solvable" if r is not None else "NO",n,flush=True)
