N=650
def analyze(x):
    x=[0]+x
    bym={}
    byd={}
    tot=0
    for d in range(1,N+1):
        t=0
        for m,i in enumerate(range(d,N+1,d),1):
            t+=x[i]
            bym[m]=bym.get(m,0)+t*t
            byd[d]=byd.get(d,0)+t*t
            tot+=t*t
    return tot,bym,byd
p,q=103,168
x=[1 if 2*((n*p)%q)<q else -1 for n in range(1,N+1)]
tot,bym,byd=analyze(x)
print("total",tot)
print("by m:",sorted(bym.items())[:30])
print("top d:",sorted(byd.items(),key=lambda t:-t[1])[:20])
print("sum d>325:",sum(v for k,v in byd.items() if k>325))
