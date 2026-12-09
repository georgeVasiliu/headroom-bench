import itertools
n=23
# 1D forbidden triples: {x,x+e,x+3e}
# find max subset of range(n) with no such triple
best=[0]
def dfs(i,mask,cur):
    if i==n:
        if cur>best[0]: best[0]=cur; best[1]=mask
        return
    if cur+(n-i)<=best[0]: return
    # try include i
    ok=True
    # triples where i is largest: i = x+3e -> x=i-3e, mid=i-2e
    for e in range(1,n):
        x=i-3*e
        if x<0: break
        mid=i-2*e
        if (mask>>x&1) and (mask>>mid&1): ok=False;break
    if ok:
        dfs(i+1,mask|(1<<i),cur+1)
    dfs(i+1,mask,cur)
best=[0,0]
dfs(0,0,0)
print(best[0],[x for x in range(n) if best[1]>>x&1])
