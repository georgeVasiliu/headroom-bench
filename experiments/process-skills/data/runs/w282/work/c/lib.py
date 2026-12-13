import random, itertools

def I_of(L):
    n=len(L); tot=0
    for r1 in range(n):
        L1=L[r1]; L2=L[r2] if False else None
        for r2 in range(r1+1,n):
            L2=L[r2]
            p1=[0]*n
            for c in range(n): p1[L1[c]]=c
            seen=[False]*n; c2=0
            for s in range(n):
                if seen[s]: continue
                t=L2[p1[s]]
                if t!=s and L2[p1[t]]==s:
                    seen[s]=True; seen[t]=True; c2+=1
            tot+=c2
    return tot

def grp(mult,n):
    return [[mult(i,j) for j in range(n)] for i in range(n)]

def z(n,a=1,b=1):
    return grp(lambda i,j:(a*i+b*j)%n,n)

def dirprod(*gs):
    # element = tuple index
    import itertools
    els=list(itertools.product(*[range(len(g)) for g in gs]))
    idx={e:i for i,e in enumerate(els)}
    n=len(els)
    L=[]
    for a in els:
        row=[]
        for b in els:
            c=tuple((gs[k][a[k]][b[k]]) for k in range(len(gs)))
            row.append(idx[c])
        L.append(row)
    return L

if __name__=='__main__':
    print('Z20',I_of(z(20)))
    print('Z2xZ10',I_of(dirprod(z(2),z(10))))
    print('Z2^2xZ5',I_of(dirprod(z(2),z(2),z(5))))
    print('V4',I_of(dirprod(z(2),z(2))))
    print('V16',I_of(dirprod(z(2),z(2),z(2),z(2))))
    print('Z5',I_of(z(5)))
    print('Z4',I_of(z(4)))
    print('Z10',I_of(z(10)))
