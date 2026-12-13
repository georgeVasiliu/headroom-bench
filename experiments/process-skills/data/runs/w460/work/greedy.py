N=650
par=list(range(N+1)); rel=[0]*(N+1)
def find(a):
    p=0
    while par[a]!=a: p^=rel[a]; a=par[a]
    return a,p
edges=[]
for d in range(1,N+1):
    k=N//d
    for j in range(1,k//2+1):
        a=(2*j-1)*d; b=2*j*d
        s=0 if d%2==1 else 1   # u_a = u_b if d odd else u_a=-u_b
        edges.append((d,a,b,s))
# process increasing d (highest weight first)
edges.sort()
viol=0; violw=0
for (d,a,b,s) in edges:
    ra,pa=find(a); rb,pb=find(b)
    if ra==rb:
        if (pa^pb)!=s: viol+=1; violw+=N//d
    else:
        par[ra]=rb; rel[ra]=pa^pb^s
# assign u by component root parity
comp={}
u=[0]*(N+1)
import random
random.seed(0)
val={}
for i in range(1,N+1):
    r,p=find(i)
    if r not in val: val[r]=random.choice([1,-1])
    u[i]= val[r] if p==0 else -val[r]
x=[0]*(N+1)
for i in range(1,N+1): x[i]= u[i] if i%2==0 else -u[i]
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; tot+=t*t
    return tot
print('violations',viol,'weighted',violw,'E',E(x))
open('greedy.txt','w').write(''.join('+' if v>0 else '-' for v in x[1:])+'\n')
# Also try: process in order of weight descending but random tie-break, many tries, pick best E
best=None
for trial in range(20):
    par[:]=range(N+1); rel[:]=[0]*(N+1)
    order=edges[:]
    random.shuffle(order)
    order.sort(key=lambda e:e[0]+random.random()*0.9)
    for (d,a,b,s) in order:
        ra,pa=find(a); rb,pb=find(b)
        if ra==rb: continue
        par[ra]=rb; rel[ra]=pa^pb^s
    val={}; uu=[0]*(N+1)
    for i in range(1,N+1):
        r,p=find(i)
        if r not in val: val[r]=1
        uu[i]=val[r] if p==0 else -val[r]
    xx=[0]*(N+1)
    for i in range(1,N+1): xx[i]= uu[i] if i%2==0 else -uu[i]
    e=E(xx)
    if best is None or e<best[0]: best=(e,xx[:])
print('best greedy E',best[0])
open('greedy2.txt','w').write(''.join('+' if v>0 else '-' for v in best[1][1:])+'\n')
