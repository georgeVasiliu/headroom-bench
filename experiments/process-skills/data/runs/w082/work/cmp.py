import numpy as np, scipy.sparse as sp, sys, subprocess
from scipy.optimize import milp, LinearConstraint, Bounds
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(p[0] for p in c); my=min(p[1] for p in c)
    return tuple(sorted((p[0]-mx,p[1]-my) for p in c))
S=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    S.add(norm(cur)); S.add(norm([(-x,y) for x,y in cur]))
S=sorted(S)
def ilp_opt(N):
    pls=[]
    for s in S:
        w=max(p[0] for p in s); h=max(p[1] for p in s)
        for dx in range(N-w):
            for dy in range(N-h):
                pls.append([(x+dx)+(y+dy)*N for x,y in s])
    nv=len(pls); rows=[];cols=[]
    for j,pl in enumerate(pls):
        for c in pl: rows.append(c);cols.append(j)
    A=sp.csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(N*N,nv))
    r=milp(-np.ones(nv),constraints=[LinearConstraint(A,-np.inf*np.ones(N*N),np.ones(N*N))],
           integrality=np.ones(nv),bounds=Bounds(0,1),options={'time_limit':20,'mip_rel_gap':0})
    return round(-r.fun), r.status
for N in [7,8,9,10,11,12,13,14]:
    best,st=ilp_opt(N)
    holes=N*N-7*best
    out=subprocess.run(['./pk%d'%N,str(holes),'20'],capture_output=True,text=True,cwd='/work/c').stderr
    # find pk's answer: run with H=holes, look for solution
    print(N,"ilp",best,"holes",holes,"| pk:",out.strip().replace("\n"," ; "))
