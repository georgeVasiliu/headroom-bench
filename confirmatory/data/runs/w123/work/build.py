import numpy as np, scipy.sparse as sp, pickle
from lib import OR
N=47
def cell(x,y): return x*N+y
rows=[];cols=[];data=[]
plist=[]
for o in OR:
    mw=max(p[0] for p in o); mh=max(p[1] for p in o)
    for dx in range(N-mw):
        for dy in range(N-mh):
            cs=[cell(p[0]+dx,p[1]+dy) for p in o]
            j=len(plist); plist.append(cs)
            for c in cs: rows.append(c); cols.append(j); data.append(1.0)
A=sp.csc_matrix((data,(rows,cols)),shape=(N*N,len(plist)))
print("placements",len(plist))
pickle.dump((A,plist),open('model.pkl','wb'))
