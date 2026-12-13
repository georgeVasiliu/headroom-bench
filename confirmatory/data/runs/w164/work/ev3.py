N=650
def contribs(x):
    out=[]
    for d in range(1,N+1):
        t=0;s=0
        for i in range(d,N+1,d):
            t+=x[i]; s+=t*t
        out.append((s,d))
    return out
def hier(B=4, pat=(1,-1,-1,1), depth=10):
    x=[0]*(N+1)
    for i in range(1,N+1):
        v=1; k=i
        for _ in range(depth):
            v*= pat[(k-1)%B]
            k=(k+B-1)//B
            if k==0: break
        x[i]=v
    return x
for B,pat in [(4,(1,1,-1,-1)),(2,(1,-1))]:
    x=hier(B,pat); c=contribs(x)
    print(B,pat,sum(s for s,d in c))
    print(sorted(c,reverse=True)[:20])
    print("by d<=16:",[(d,s) for s,d in c if d<=16])
