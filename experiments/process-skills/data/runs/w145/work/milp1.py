import numpy as np, highspy, sys, time
N=47
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cs):
    mx=min(c[0] for c in cs); my=min(c[1] for c in cs)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cs))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
pls=[]
for s in shapes:
    w=max(c[0] for c in s)+1; h=max(c[1] for c in s)+1
    for tx in range(N-w+1):
        for ty in range(N-h+1):
            pls.append([(x+tx)*N+(y+ty) for (x,y) in s])
n=len(pls); print('placements',n,flush=True)
h=highspy.Highs()
h.setOptionValue('output_flag',True)
h.setOptionValue('time_limit',float(sys.argv[1]))
h.setOptionValue('mip_rel_gap',0.0)
# add cols
h.addVars(n)
h.changeColsCost(n, np.arange(n,dtype=np.int32), np.ones(n))
h.changeColsIntegrality(n, np.arange(n,dtype=np.int32), np.array([highspy.HighsVarType.kInteger]*n))
lo=np.zeros(n); hi=np.ones(n)
h.changeColsBounds(n, np.arange(n,dtype=np.int32), lo, hi)
# constraints: cell <= 1
from collections import defaultdict
byc=defaultdict(list)
for j,cells in enumerate(pls):
    for c in cells: byc[c].append(j)
for c in range(N*N):
    js=byc[c]
    h.addRow(0.0,1.0,len(js), np.array(js,dtype=np.int32), np.ones(len(js)))
h.setOptionValue('presolve','on')
t0=time.time()
h.run()
print('time',time.time()-t0,flush=True)
sol=h.getSolution(); print('info',h.getInfo().objective_function_value, h.getInfo().mip_gap, flush=True)
x=np.array(sol.col_value)
sel=[pls[j] for j in range(n) if x[j]>0.5]
print('pieces',len(sel),flush=True)
with open('milp_sol.txt','w') as f:
    for cells in sel:
        f.write(' '.join('%d %d'%(c//N,c%N) for c in cells)+'\n')
