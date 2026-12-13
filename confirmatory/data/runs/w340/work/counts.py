def ic(L, verbose=False):
    n=len(L); tot=0; good=0
    hist={}
    for r1 in range(n):
        for r2 in range(r1+1,n):
            a=L[r1]; b=L[r2]
            sig=[0]*n
            for c in range(n): sig[a[c]]=b[c]
            c2=0; seen=[False]*n
            for x in range(n):
                if not seen[x] and sig[x]!=x:
                    y=sig[x]
                    if sig[y]==x:
                        c2+=1; seen[x]=True; seen[y]=True
            tot+=c2; hist[c2]=hist.get(c2,0)+1
            if c2==n//2: good+=1
    if verbose: print(sorted(hist.items()))
    return tot,good

def dihedral(m):
    els=[(i,k) for i in range(2) for k in range(m)]
    idx={e:t for t,e in enumerate(els)}
    def mul(a,b):
        i,k=a; j,l=b
        return ((i+j)%2, (k + (l if i==0 else -l))%m)
    return [[idx[mul(els[r],els[c])] for c in range(len(els))] for r in range(len(els))]

L=dihedral(10); print("D10", ic(L,True))
L5=dihedral(5); print("D5", ic(L5,True))

def blowup(A):
    m=len(A)
    return [[(A[I][K])*2+(i+k)%2 for K in range(m) for k in range(2)] for I in range(m) for i in range(2)]
B=blowup(L5); print("blowup D5", ic(B,True))
