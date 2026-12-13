import sys
def load(p):
    L=[[int(x) for x in l.split()] for l in open(p) if l.strip()]
    return L
def paircnt(a,b):
    n=len(a); p=[0]*n
    for c in range(n): p[a[c]]=b[c]
    return sum(1 for x in range(n) if p[x]>x and p[p[x]]==x)
L=load(sys.argv[1]); n=len(L)
print("n",n)
tot=0; rows=[]
for i in range(n):
    r=[]
    for j in range(n):
        r.append(paircnt(L[i],L[j]) if i!=j else -1)
    rows.append(r); tot+=sum(x for x in r if x>0)
print("score",tot)
for r in rows: print(" ".join("%2d"%x for x in r))
