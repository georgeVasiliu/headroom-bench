import sys
sys.setrecursionlimit(100000)
def shapeset(S):
    def norm(cells):
        mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
        return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
    sh=set(); cur=list(S)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        sh.add(norm(cur)); sh.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(sh)
def solve(S,W,H,limit=200000,allowholes=0):
    shapes=shapeset(S); k=len(S)
    idx=lambda x,y:y*W+x
    cov=[False]*(W*H)
    pls=[]
    for s in shapes:
        w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
        for dy in range(H-h+1):
            for dx in range(W-w+1):
                pls.append([idx(s[i][0]+dx,s[i][1]+dy) for i in range(k)])
    bycell=[[] for _ in range(W*H)]
    for p in pls:
        for c in p: bycell[c].append(p)
    cnt=[0]; holes=[0]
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
        if holes[0]<allowholes:
            holes[0]+=1; cov[c]=True
            r=dfs()
            if r is not None: return r
            cov[c]=False; holes[0]-=1
        return None
    r=dfs()
    return (len(r) if r is not None else None),cnt[0]
print("L-tromino 3x2:",solve([(0,0),(0,1),(1,0)],3,2))
print("L-tetromino 4x2:",solve([(0,0),(0,1),(0,2),(1,0)],4,2))
print("T-tetromino 4x4:",solve([(0,0),(1,0),(2,0),(1,1)],4,4))
print("hept 7x4 allow 7 holes:",solve([(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)],7,4,allowholes=7))
print("hept 7x7 allow 7 holes:",solve([(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)],7,7,allowholes=7))
print("hept 14x14 allow 7 holes:",solve([(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)],14,14,allowholes=7,limit=300000))
