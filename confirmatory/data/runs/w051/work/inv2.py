import itertools, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((x-mx,y-my) for x,y in c))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
shapes=sorted(shapes)
def analyze(p):
    vecs=set()
    for s in shapes:
        for tx in range(p):
            for ty in range(p):
                cnt=[0]*(p*p)
                for (x,y) in s:
                    cnt[((x+tx)%p)*p+((y+ty)%p)]+=1
                vecs.add(tuple(cnt))
    C=[0]*(p*p)
    for x in range(N):
        for y in range(N):
            C[(x%p)*p+(y%p)]+=1
    return sorted(vecs),C

def feasible_h(p, hlist):
    vecs,C=analyze(p)
    m=len(vecs); k=p*p
    # vars: x_0..x_{m-1}
    A=np.array(vecs,dtype=float).T  # k x m
    # A x = C - h
    b=np.array(C,dtype=float)-np.array(hlist,dtype=float)
    Aeq=np.vstack([A, np.ones((1,m))])
    beq=np.concatenate([b,[315.0]])
    res=milp(c=np.zeros(m), constraints=LinearConstraint(Aeq,beq,beq), integrality=np.ones(m), bounds=Bounds(0,np.inf))
    return res.status==0, res

def holes(total,k):
    if k==1:
        yield (total,); return
    for i in range(total+1):
        for rest in holes(total-i,k-1):
            yield (i,)+rest

p=2
ok2=[]
for h in holes(4,4):
    f,_=feasible_h(p,h)
    if f: ok2.append(h)
print('p2 feasible holes:',len(ok2))
print(ok2)

p=3
ok3=[]
for h in holes(4,9):
    f,_=feasible_h(p,h)
    if f: ok3.append(h)
print('p3 feasible holes:',len(ok3))
for h in ok3: print(h)
