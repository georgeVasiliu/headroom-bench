def er_graph(q):
    pts=[]
    for b in range(q):
        for c in range(q): pts.append((1,b,c))
    for c in range(q): pts.append((0,1,c))
    pts.append((0,0,1))
    n=len(pts)
    adj=[set() for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            x,y=pts[i],pts[j]
            if (x[0]*y[0]+x[1]*y[1]+x[2]*y[2])%q==0:
                adj[i].add(j); adj[j].add(i)
    return pts,adj

def counts(adj,n,limit=None):
    bits=[sum(1<<j for j in a) for a in adj]
    c4=0
    for u in range(n):
        for v in range(u+1,n):
            if bin(bits[u]&bits[v]).count('1')>=2: c4+=1
    cnt=0
    for a in range(n):
        A=bits[a]
        for x in adj[a]:
            for y in adj[x]:
                if y==a: continue
                for z in adj[y]:
                    if z==x or z==a: continue
                    cnt+= bin(bits[z]&A).count('1')
    return c4,cnt//10

for q in [7,8,9]:
    pts,adj=er_graph(q)
    n=len(pts); e=sum(len(a) for a in adj)//2
    print(q,"n",n,"e",e, "degseq", sorted(set(len(a) for a in adj)))
    c4,c5=counts(adj,n)
    print("   c4pairs",c4,"c5",c5)
