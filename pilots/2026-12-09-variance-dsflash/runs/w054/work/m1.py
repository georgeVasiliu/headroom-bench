import sys
def m1(n):
    best=[0,0]
    def dfs(i,mask,cur):
        if i==n:
            if cur>best[0]: best[0]=cur; best[1]=mask
            return
        if cur+(n-i)<=best[0]: return
        ok=True
        for e in range(1,n):
            x=i-3*e
            if x<0: break
            mid=i-2*e
            if (mask>>x&1) and (mask>>mid&1): ok=False;break
        if ok: dfs(i+1,mask|(1<<i),cur+1)
        dfs(i+1,mask,cur)
    dfs(0,0,0)
    return best[0],[x for x in range(n) if best[1]>>x&1]
for n in range(1,24):
    v,s=m1(n); print(n,v,v*v, s if n<=12 else '',flush=True)
