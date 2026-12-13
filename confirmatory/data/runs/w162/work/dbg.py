def reduced(n):
    L=[[0]*n for _ in range(n)]
    L[0]=list(range(n))
    for i in range(n): L[i][0]=i
    col=[set([L[0][j]]) for j in range(n)]
    row=[set(L[i]) for i in range(n)]
    res=[]
    def rec(i,j):
        if i==n: res.append(L); return
        if j==n: rec(i+1,1); return
        for v in range(n):
            if v in row[i] or v in col[j]: continue
            L[i][j]=v; row[i].add(v); col[j].add(v)
            rec(i,j+1)
            row[i].discard(v); col[j].discard(v)
    rec(1,1)
    return res
r=reduced(5); print(len(r))
