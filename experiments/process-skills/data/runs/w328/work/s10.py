import sys
def score(P):
    n=len(P); c=0
    for i in range(n):
        for j in range(i+1,n):
            sig=[0]*n
            for x in range(n): sig[P[i][x]]=P[j][x]
            for s in range(n):
                if sig[s]>s and sig[sig[s]]==s: c+=1
    return c
for f in sys.argv[1:]:
    P=[list(map(int,l.split())) for l in open(f) if l.strip()]
    print(f,score(P))
