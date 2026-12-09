import itertools,sys
from collections import Counter
def load(p): return [list(map(int,l.split())) for l in open(p) if l.strip()]
def stats(p):
    M=load(p);R=len(M);K=len(M[0])
    cols=[[M[r][c] for r in range(R)] for c in range(K)]
    cov={}
    for i,j,l in itertools.combinations(range(K),3):
        cov[(i,j,l)]=len(set((cols[i][r],cols[j][r],cols[l][r]) for r in range(R)))
    print(p,"score",sum(cov.values()),"min",min(cov.values()))
    print(sorted(Counter(cov.values()).items()))
    # triples among first 13
    print("first13 avg", sum(v for k,v in cov.items() if k[2]<13)/286)
    print("with extras avg", sum(v for k,v in cov.items() if k[2]>=13)/274)
    D=0
    for i,j in itertools.combinations(range(K),2):
        cnt=Counter((cols[i][r],cols[j][r]) for r in range(R))
        D+=sum(max(0,3-cnt.get((a,b),0)) for a in range(3) for b in range(3))
    print("sumD",D,"bound",15120-14*D/3)
    print([sorted(Counter(c).values()) for c in cols])
stats('/work/r2.txt')
stats('/work/r1.txt')
