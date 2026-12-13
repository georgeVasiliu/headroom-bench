def count(L,n=20):
    cnt=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                x=a[c1];y=b[c1]
                for c2 in range(c1+1,n):
                    if a[c2]==y and b[c2]==x: cnt+=1
    return cnt
def check(L,n=20):
    for r in L:
        if sorted(r)!=list(range(n)): return False
    for c in range(n):
        if len(set(L[r][c] for r in range(n)))!=n: return False
    return True
def save(L,path='solution.txt'):
    open(path,'w').write("\n".join(" ".join(map(str,r)) for r in L)+"\n")
