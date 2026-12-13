def load(p):
    return [[int(x) for x in l.split()] for l in open(p) if l.strip()]
def paircnt(a,b):
    n=len(a); p=[0]*n
    for c in range(n): p[a[c]]=b[c]
    return sum(1 for x in range(n) if p[x]>x and p[p[x]]==x)
def analyze(p):
    L=load(p); n=len(L)
    # normalize: relabel symbols so row0 = identity on columns
    inv={}
    for c in range(n): inv[L[0][c]]=c
    M=[[inv[L[r][c]] for c in range(n)] for r in range(n)]
    print("normalized square:")
    for r in M: print(" ".join("%2d"%x for x in r))
    # check group: rows as perms, closed under composition?
    perms=[tuple(r) for r in M]
    S=set(perms)
    closed=all(tuple(perms[i][perms[j][k]] for k in range(n)) in S for i in range(n) for j in range(n))
    print("closed under composition (group table up to isotopy):",closed)
    # column analysis
    T=[[M[c][r] for c in range(n)] for r in range(n)]
    print("col-pair zero structure:")
    for i in range(n):
        z=[j for j in range(n) if j!=i and paircnt([M[r][i] for r in range(n)],[M[r][j] for r in range(n)])==0]
        print(i,z)
analyze("b12.txt")
