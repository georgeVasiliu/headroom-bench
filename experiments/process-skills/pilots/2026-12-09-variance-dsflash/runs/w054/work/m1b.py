def m1(n):
    best=[0,0]
    def ok(mask,i):
        # adding i; check all pairs a<b<i with gaps ratio 1:2
        idx=[x for x in range(i) if mask>>x&1]
        for ii in range(len(idx)):
            for jj in range(ii+1,len(idx)):
                a,b=idx[ii],idx[jj]
                if (b-a)==2*(i-b) or (i-b)==2*(b-a): return False
        return True
    def dfs(i,mask,cur):
        if i==n:
            if cur>best[0]: best[0]=cur; best[1]=mask
            return
        if cur+(n-i)<=best[0]: return
        if ok(mask,i): dfs(i+1,mask|(1<<i),cur+1)
        dfs(i+1,mask,cur)
    dfs(0,0,0)
    return best[0],[x for x in range(n) if best[1]>>x&1]
for n in range(1,24):
    v,s=m1(n); print(n,v,v*v,s,flush=True)
