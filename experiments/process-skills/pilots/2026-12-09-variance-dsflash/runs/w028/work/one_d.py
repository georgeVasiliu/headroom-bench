# max subset A of {0..22} with no distinct p,q,r: p+2q=3r
n=23
# forbidden triples
tri=[]
for p in range(n):
    for q in range(n):
        if p==q: continue
        s=p+2*q
        if s%3==0:
            r=s//3
            if r!=p and r!=q:
                tri.append((p,q,r))
print(len(tri))
tri=[tuple(sorted(t)) for t in tri]
tri=sorted(set(tri))
print(len(tri))
best=[0,None]
import sys
sys.setrecursionlimit(10000)
# simple DFS over vertices in order, with edge check
verts=list(range(n))
adj={v:[] for v in verts}
for a,b,c in tri:
    adj[a].append((b,c)); adj[b].append((a,c)); adj[c].append((a,b))
# DFS
cur=set()
def dfs(i):
    if len(cur)+(n-i)<=best[0]: return
    if i==n:
        if len(cur)>best[0]:
            best[0]=len(cur); best[1]=sorted(cur)
            print(best[0],best[1],flush=True)
        return
    v=i
    # try include
    ok=all(not((a in cur) and (b in cur)) for a,b in adj[v])
    if ok:
        cur.add(v); dfs(i+1); cur.remove(v)
    dfs(i+1)
dfs(0)
print("BEST",best)
