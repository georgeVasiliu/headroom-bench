import itertools,sys
def load(p):
    return [list(map(int,l.split())) for l in open(p) if l.strip()]
M=load('/work/t2.txt');R=len(M);K=len(M[0])
cols=[[M[r][c] for r in range(R)] for c in range(K)]
cov=[]
for i,j,l in itertools.combinations(range(K),3):
    cov.append(len(set((cols[i][r],cols[j][r],cols[l][r]) for r in range(R))))
print("score",sum(cov),"min",min(cov),"max",max(cov))
from collections import Counter
print(Counter(cov))
D=0
for i,j in itertools.combinations(range(K),2):
    cnt=Counter((cols[i][r],cols[j][r]) for r in range(R))
    d=sum(max(0,3-cnt.get((a,b),0)) for a in range(3) for b in range(3))
    D+=d
print("sum D",D, "bound", 15120-14*D/3)
# column value counts
print([sorted(Counter(c).values()) for c in cols])
