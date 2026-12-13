import itertools, random
def score(M):
    R=len(M);K=len(M[0])
    cols=[[M[r][c] for r in range(R)] for c in range(K)]
    tot=0
    for i,j,l in itertools.combinations(range(K),3):
        tot+=len(set((cols[i][r],cols[j][r],cols[l][r]) for r in range(R)))
    return tot
# GF(3)^3 rows
rows=list(itertools.product(range(3),repeat=3))
dirs=[(1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,2,0),(1,0,1),(1,0,2),(0,1,1),(0,1,2),(1,1,1),(1,1,2),(1,2,1),(1,2,2)]
def lin(a,x): return (a[0]*x[0]+a[1]*x[1]+a[2]*x[2])%3
M=[]
for x in rows:
    M.append([lin(a,x) for a in dirs])
# add 3 extra columns
for name,f in [('x1^2',lambda x:x[0]*x[0]%3),('x1x2',lambda x:x[0]*x[1]%3),('x2^2',lambda x:x[1]*x[1]%3)]:
    for idx,x in enumerate(rows):
        M[idx].append(f(x))
# add 4 extra random rows
random.seed(1)
for _ in range(4):
    M.append([random.randrange(3) for _ in range(16)])
print(score(M))
with open('/work/init1.txt','w') as f:
    for row in M: f.write(' '.join(map(str,row))+'\n')
# variant: extra columns random
random.seed(2)
M2=[r[:13] for r in M[:27]]
for r in M2:
    r.extend(random.randrange(3) for _ in range(3))
for _ in range(4):
    M2.append([random.randrange(3) for _ in range(16)])
print(score(M2))
with open('/work/init2.txt','w') as f:
    for row in M2: f.write(' '.join(map(str,row))+'\n')
