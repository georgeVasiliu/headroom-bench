def count_inter(L):
    n=len(L); tot=0
    pos=[0]*(n*n)
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            used=[]
            for c in range(n):
                k=a[c]*n+b[c]; pos[k]=c+1; used.append(k)
            for c in range(n):
                p=pos[b[c]*n+a[c]]
                if p and p-1>c: tot+=1
            for k in used: pos[k]=0
    return tot

def table(op, elems):
    idx={e:i for i,e in enumerate(elems)}
    return [[idx[op(x,y)] for y in elems] for x in elems]

def show(name,L): print(name,"n=%d"%len(L),"I=",count_inter(L))

E=list(range(20)); show("Z20", table(lambda x,y:(x+y)%20,E))
E=[(i,j) for i in range(2) for j in range(10)]
show("Z2xZ10", table(lambda x,y:((x[0]+y[0])%2,(x[1]+y[1])%10),E))
E=[(i,j) for i in range(4) for j in range(5)]
show("Z4xZ5", table(lambda x,y:((x[0]+y[0])%4,(x[1]+y[1])%5),E))
E=[(i,j,k) for i in range(2) for j in range(2) for k in range(5)]
show("Z2^2xZ5", table(lambda x,y:((x[0]+y[0])%2,(x[1]+y[1])%2,(x[2]+y[2])%5),E))
def perm_mul(p,q): return tuple(p[q[i]] for i in range(len(q)))
rots=[tuple((i+k)%10 for i in range(10)) for k in range(10)]
s=tuple((-i)%10 for i in range(10))
Elems=rots+[perm_mul(rots[k],s) for k in range(10)]
show("D10", table(perm_mul,Elems))
E=[(i,j) for i in range(5) for j in range(4)]
show("Z5:Z4", table(lambda x,y:((x[0]+pow(2,x[1],5)*y[0])%5,(x[1]+y[1])%4),E))
# sanity: brute force cross-check on small random latin square
import random
def brute(L):
    n=len(L);c=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            for x in range(n):
                for y in range(x+1,n):
                    if L[r1][x]==L[r2][y] and L[r1][y]==L[r2][x]: c+=1
    return c
L=[[(i+j)%20 for j in range(20)] for i in range(20)]
print("brute Z20:",brute(L), "fast:",count_inter(L))
