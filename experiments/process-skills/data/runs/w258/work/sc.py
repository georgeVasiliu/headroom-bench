import sys
def score(L):
    n=len(L); cnt=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            a=L[r1]; b=L[r2]
            for c1 in range(n):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,n):
                    if a[c2]==y and b[c2]==x: cnt+=1
    return cnt
L=[list(map(int,l.split())) for l in open(sys.argv[1]) if l.strip()]
print(score(L))
