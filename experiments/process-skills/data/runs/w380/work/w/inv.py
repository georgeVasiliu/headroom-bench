N=20
def mul(u,v):
    a,b=divmod(u,2); c,d=divmod(v,2)
    return 2*((a + (c if b==0 else (-c)%10))%10) + (b+d)%2
inv=[u for u in range(N) if mul(u,u)==0]
print("involutions",len(inv),inv)
L=[[mul(i,j) for j in range(N)] for i in range(N)]
# per pair counts
from collections import Counter
def cyc2(a,b):
    pos=[0]*N
    for c in range(N): pos[L[a][c]]=c
    cnt=0
    for x in range(N):
        y=L[b][pos[x]]
        if y!=x and L[b][pos[y]]==x: cnt+=1
    return cnt//2
c=Counter()
for i in range(N):
    for j in range(i+1,N):
        c[cyc2(i,j)]+=1
print(sorted(c.items()))
print("total",sum(k*v for k,v in c.items()))
