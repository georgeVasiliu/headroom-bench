import sys
def max1d(n):
    # triples (i,i+d,i+3d) within [0,n)
    by_max=[[] for _ in range(n)]
    for i in range(n):
        for d in range(1,n):
            j=i+d; k=i+3*d
            if k<n: by_max[k].append((i,j,k))
    best=[0]
    cur=[]
    def dfs(pos):
        if pos==n:
            if len(cur)>best[0]: best[0]=len(cur)
            return
        # bound
        if len(cur)+(n-pos)<=best[0]: return
        # try include
        ok=True
        for t in by_max[pos]:
            if t[0] in curset and t[1] in curset: ok=False;break
        if ok:
            cur.append(pos);curset.add(pos)
            dfs(pos+1)
            cur.pop();curset.remove(pos)
        dfs(pos+1)
    curset=set()
    dfs(0)
    return best[0]
for n in range(1,24):
    print(n,max1d(n))
