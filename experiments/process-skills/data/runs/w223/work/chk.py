import sys
def load(p):
    L=[[int(x) for x in ln.split()] for ln in open(p) if ln.strip()]
    return L
def check(L):
    n=len(L)
    ok=all(sorted(r)==list(range(n)) for r in L) and all(sorted(L[r][c] for r in range(n))==list(range(n)) for c in range(n))
    if not ok: return "NOTLATIN"
    ks={}
    A=0
    tot=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            pos=[0]*n
            for c in range(n): pos[L[r2][c]]=c
            pi=[pos[L[r1][c]] for c in range(n)]
            cnt=sum(1 for c in range(n) if pi[pi[c]]==c and pi[c]>c)
            tot+=cnt; ks[cnt]=ks.get(cnt,0)+1
    return "OK score=%d dist=%s"%(tot,sorted(ks.items()))
for p in sys.argv[1:]:
    L=load(p); print(p, check(L))
