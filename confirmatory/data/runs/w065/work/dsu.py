N=650
par=list(range(N+1)); rel=[0]*(N+1)  # rel[i] = x_i / x_parent
def find(a):
    if par[a]==a: return a,0
    r,p=find(par[a])
    par[a]=r; rel[a]^=p
    return par[a],rel[a]
def union(a,b,w):  # x_a * x_b = (-1)^w  i.e. x_a = x_b * (-1)^w
    ra,pa=find(a); rb,pb=find(b)
    if ra==rb:
        return (pa^pb)==w
    par[ra]=rb; rel[ra]=pa^pb^w
    return True
bad=0; edges=0
for d in range(1,N+1,2):
    L=N//d
    for i in range(1,L//2+1):
        a=d*(2*i-1); b=d*2*i
        if not union(a,b,1): bad+=1
        edges+=1
print("level-1 pairing: edges",edges,"inconsistent",bad)
comps=len(set(find(i)[0] for i in range(1,N+1)))
print("components",comps)
