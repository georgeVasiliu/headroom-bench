N=20
def count(L):
    tot=0
    for r1 in range(N):
        a=L[r1]
        for r2 in range(r1+1,N):
            b=L[r2]
            s=set()
            for c in range(N): s.add((a[c],b[c]))
            for (x,y) in s:
                if x<y and (y,x) in s: tot+=1
    return tot
rows=[(i,j) for i in range(10) for j in range(2)]
def mul(g,h):
    i,j=g; i2,j2=h
    return ((i + (i2 if j==0 else -i2))%10, (j+j2)%2)
idx={g:k for k,g in enumerate(rows)}
L=[[idx[mul(rows[r],rows[c])] for c in range(20)] for r in range(20)]
print("D10",count(L))
# cyclic
L2=[[(r+c)%20 for c in range(20)] for r in range(20)]
print("Z20",count(L2))
