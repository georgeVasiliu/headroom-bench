import numpy as np, random, math, sys, time
from scipy.optimize import minimize

N=28
W=2.0; H=1.6
CX=1.0; CY=1.0

def unpack(z):
    x=z[:N]; y=z[N:2*N]; r=z[2*N:]
    return x,y,r

def objs(z):
    return -z[2*N:].sum()

def objg(z):
    g=np.zeros_like(z); g[2*N:]=-1.0; return g

# constraint list: g_k(z)>=0
def cons(z):
    x,y,r=unpack(z)
    C=[]
    C.append(x-r); C.append(y-r); C.append(W-x-r); C.append(H-y-r)
    dx=np.maximum(CX-x,0.0); dy=np.maximum(CY-y,0.0)
    C.append(np.sqrt(dx*dx+dy*dy)-r)
    # pairs
    X=x[:,None]-x[None,:]; Y=y[:,None]-y[None,:]
    D=np.sqrt(X*X+Y*Y)
    iu=np.triu_indices(N,1)
    C.append(D[iu]-r[iu[0]]-r[iu[1]])
    return np.concatenate(C)

def cons_jac(z):
    x,y,r=unpack(z)
    n=len(z)
    rows=[];cols=[];vals=[]
    def addrow(k, entries):
        for (c,v) in entries:
            rows.append(k);cols.append(c);vals.append(v)
    k=0
    for i in range(N):
        addrow(k,[(i,1.0),(2*N+i,-1.0)]); k+=1
    for i in range(N):
        addrow(k,[(N+i,1.0),(2*N+i,-1.0)]); k+=1
    for i in range(N):
        addrow(k,[(i,-1.0),(2*N+i,-1.0)]); k+=1
    for i in range(N):
        addrow(k,[(N+i,-1.0),(2*N+i,-1.0)]); k+=1
    for i in range(N):
        dx=max(CX-x[i],0.0); dy=max(CY-y[i],0.0)
        d=math.sqrt(dx*dx+dy*dy)
        e=[(2*N+i,-1.0)]
        if d>1e-15:
            if dx>0: e.append((i,-dx/d))
            if dy>0: e.append((N+i,-dy/d))
        addrow(k,e); k+=1
    iu=np.triu_indices(N,1)
    for (a,b) in zip(iu[0],iu[1]):
        X=x[a]-x[b]; Y=y[a]-y[b]; d=math.sqrt(X*X+Y*Y)
        e=[]
        if d>1e-15:
            e.append((a,X/d)); e.append((b,-X/d)); e.append((N+a,Y/d)); e.append((N+b,-Y/d))
        e.append((2*N+a,-1.0)); e.append((2*N+b,-1.0))
        addrow(k,e); k+=1
    return np.array(rows),np.array(cols),np.array(vals)

def cons_jac_dense(z):
    import scipy.sparse as sp
    r,c,v=cons_jac(z)
    m=len(np.concatenate([np.zeros(0)]))
    return sp.coo_matrix((v,(r,c)),shape=(m_max(),len(z))).toarray()

def m_max():
    return N*5+N*(N-1)//2

def solve(z0, maxiter=500):
    consd=[{'type':'ineq','fun':cons,'jac':cons_jac_dense}]
    res=minimize(objs,z0,jac=objg,constraints=consd,bounds=[(0,W)]*N+[(0,H)]*N+[(1e-9,1.0)]*N,
                 method='SLSQP',options={'maxiter':maxiter,'ftol':1e-12})
    return res

def sparse_from(t):
    return t

def total(z):
    return z[2*N:].sum()

def init_lattice():
    pts=[]
    ny=5; 
    rows=[(0.0,1.0,9),(1.0,1.6,5)]
    # simple lattice in L
    cand=[]
    step=0.2
    for i in range(10):
        for j in range(8):
            x=0.1+ i*0.2; y=0.1+j*0.2
            if x>1.0 and y>1.0: continue
            cand.append((x,y))
    cand=np.array(cand)
    idx=np.random.choice(len(cand),N,replace=False)
    x=cand[idx,0].copy(); y=cand[idx,1].copy()
    r=np.full(N,0.05)
    return np.concatenate([x,y,r])

if __name__=='__main__':
    best=None;bestv=-1
    t0=time.time()
    it=0
    while time.time()-t0<float(sys.argv[1] if len(sys.argv)>1 else 30):
        it+=1
        z0=init_lattice()
        try:
            res=solve(z0,300)
        except Exception as e:
            continue
        z=res.x
        v=total(z)
        if cons(z).min()>=-1e-9:
            if v>bestv:
                bestv=v;best=z.copy()
                print(it, repr(v), flush=True)
                np.save('/work/best.npy',best)
    print('done',it,bestv)
