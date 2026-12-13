import itertools, time

def count_inter(L):
    n=len(L); tot=0
    pos=[0]*(n*n)
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c in range(n):
                pos[a[c]*n+b[c]]=c+1
            for c in range(n):
                p=pos[b[c]*n+a[c]]
                if p and p-1>c: tot+=1
    return tot

def table(op, elems):
    idx={e:i for i,e in enumerate(elems)}
    n=len(elems)
    return [[idx[op(x,y)] for y in elems] for x in elems]

def close(op, elems):
    return all(op(x,y) in set(elems) for x in elems for y in elems)

def show(name,L):
    print(name, "n=%d"%len(L), "I=", count_inter(L))

# Z20
E=list(range(20))
show("Z20", table(lambda x,y:(x+y)%20, E))
# Z2xZ10
E=[(i,j) for i in range(2) for j in range(10)]
show("Z2xZ10", table(lambda x,y:((x[0]+y[0])%2,(x[1]+y[1])%10), E))
# Z4xZ5
E=[(i,j) for i in range(4) for j in range(5)]
show("Z4xZ5", table(lambda x,y:((x[0]+y[0])%4,(x[1]+y[1])%5), E))
# Z2^2xZ5
E=[(i,j,k) for i in range(2) for j in range(2) for k in range(5)]
show("Z2^2xZ5", table(lambda x,y:((x[0]+y[0])%2,(x[1]+y[1])%2,(x[2]+y[2])%5), E))
# Dihedral order 20 as perms of 10
def perm_mul(p,q): # (p*q)(i)=p[q[i]]
    return tuple(p[q[i]] for i in range(len(q)))
r=tuple((i+1)%10 for i in range(10))
s=tuple((-i)%10 for i in range(10))
E=[perm_mul(s,tuple((i+k)%10 for i in range(10))) if 0 else None for k in range(10)]
rots=[tuple((i+k)%10 for i in range(10)) for k in range(10)]
Elems=rots+[perm_mul(rots[k],s) for k in range(10)]
show("D10", table(perm_mul, Elems))
# dicyclic Q20: a^10=1, x^2=a^5, x^-1 a x = a^-1
def mk_dic():
    # elements (a^i) and (a^i x); represent as perms on 20 pts? use abstract mult
    pass
# Frobenius Z5:Z4: elements (i,j) i in Z5, j in Z4 ; (i,j)*(k,l) = (i + 2^j k, j+l)
E=[(i,j) for i in range(5) for j in range(4)]
show("Z5:Z4", table(lambda x,y:((x[0]+ pow(2,x[1],5)*y[0])%5,(x[1]+y[1])%4), E))
