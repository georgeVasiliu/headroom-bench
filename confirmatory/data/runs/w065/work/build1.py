N=650
par=list(range(N+1)); rel=[0]*(N+1)
def find(a):
    if par[a]==a: return a,0
    r,p=find(par[a]); par[a]=r; rel[a]^=p; return par[a],rel[a]
def union(a,b,w):
    ra,pa=find(a); rb,pb=find(b)
    if ra==rb: return (pa^pb)==w
    par[ra]=rb; rel[ra]=pa^pb^w; return True
for d in range(1,N+1,2):
    L=N//d
    for i in range(1,L//2+1):
        assert union(d*(2*i-1), d*2*i, 1)
# assign
val=[None]*(N+1)
roots=set(find(i)[0] for i in range(1,N+1))
print("components:",len(roots))
r0=find(1)[0]
for i in range(1,N+1):
    r,p=find(i)
    # x_i = x_root * (-1)^p ; set x_root=+1 if r==r0 else ?
    val[i]= 1 if (p==0) else -1
    if r!=r0:
        val[i]= -val[i]
x=val[1:]
def energy(x,N):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; E+=t*t
    return E
print("E=",energy(x,N))
# check odd-d minimality
O=0
for d in range(1,N+1,2):
    t=0;e=0
    for i in range(d,N+1,d):
        t+=x[i-1]; e+=t*t
    O+=e
    assert e==-(-(N//d)//2), (d,e)
print("odd-d total",O,"== sum ceil",sum(-(-(N//d)//2) for d in range(1,N+1,2)))
print("".join('+' if v>0 else '-' for v in x))
open('build1.txt','w').write("".join('+' if v>0 else '-' for v in x)+"\n")
