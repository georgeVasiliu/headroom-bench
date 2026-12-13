def all_max1d(n):
    by_max=[[] for _ in range(n)]
    for i in range(n):
        for d in range(1,n):
            j=i+d; k=i+3*d
            if k<n: by_max[k].append((i,j,k))
    best=[0]; sols=[]
    cur=[];curset=set()
    def dfs(pos):
        if pos==n:
            if len(cur)>best[0]: best[0]=len(cur); sols.clear(); sols.append(tuple(cur))
            elif len(cur)==best[0]: sols.append(tuple(cur))
            return
        if len(cur)+(n-pos)<best[0]: return
        ok=True
        for t in by_max[pos]:
            if t[0] in curset and t[1] in curset: ok=False;break
        if ok:
            cur.append(pos);curset.add(pos)
            dfs(pos+1)
            cur.pop();curset.remove(pos)
        dfs(pos+1)
    dfs(0)
    return best[0],sols
b,s=all_max1d(23)
print(b,len(s))
for x in s[:20]: print(x)
