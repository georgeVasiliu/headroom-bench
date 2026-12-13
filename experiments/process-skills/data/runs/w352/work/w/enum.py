import sys
from collections import Counter

def count_inter(L,N):
    cnt=0
    for r1 in range(N):
        a=L[r1]
        for r2 in range(r1+1,N):
            b=L[r2]
            for c1 in range(N):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,N):
                    if a[c2]==y and b[c2]==x: cnt+=1
    return cnt

def enum(N):
    L=[[0]*N for _ in range(N)]
    L[0]=list(range(N))
    used=[[False]*N for _ in range(N)]
    for c in range(N): used[c][L[0][c]]=True
    results=[]
    cols=list(range(1,N))
    def rec(r):
        if r==N:
            results.append(count_inter(L,N))
            return
        L[r][0]=r
        if used[0][r]: return
        used[0][r]=True
        usedperm=[False]*N
        usedperm[r]=True
        def rec2(idx):
            if idx==len(cols):
                rec(r+1)
                return
            c=cols[idx]
            for s in range(N):
                if usedperm[s] or used[c][s]: continue
                L[r][c]=s
                used[c][s]=True; usedperm[s]=True
                rec2(idx+1)
                used[c][s]=False; usedperm[s]=False
        rec2(0)
        used[0][r]=False
    rec(1)
    return results

N=int(sys.argv[1])
res=enum(N)
print("N",N,"count",len(res),"max",max(res))
print(Counter(res).most_common(12))
