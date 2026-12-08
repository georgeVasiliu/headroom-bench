import numpy as np
from scipy.optimize import minimize
import sys, time

N=28
W,H=2.0,1.6
IU=np.triu_indices(N,1)

def cons(z):
    X=z[0::3];Y=z[1::3];R=z[2::3]
    out=[]
    out.append(X-R); out.append(Y-R); out.append(W-X-R); out.append(H-Y-R)
    dx=np.maximum(1-X,0); dy=np.maximum(1-Y,0)
    out.append(dx*dx+dy*dy-R*R)
    Xi=X[IU[0]];Xj=X[IU[1]];Yi=Y[IU[0]];Yj=Y[IU[1]];Ri=R[IU[0]];Rj=R[IU[1]]
    out.append((Xi-Xj)**2+(Yi-Yj)**2-(Ri+Rj)**2)
    return np.concatenate(out)

def jac_cons(z):
    X=z[0::3];Y=z[1::3];R=z[2::3]
    rows=[]
    def base(n):
        return np.zeros((n,3*N))
    # X-R>=0
    J=base(N); idx=np.arange(N); J[idx,3*idx]=1; J[idx,3*idx+2]=-1; rows.append(J)
    J=base(N); J[idx,3*idx+1]=1; J[idx,3*idx+2]=-1; rows.append(J)
    J=base(N); J[idx,3*idx]=-1; J[idx,3*idx+2]=-1; rows.append(J)
    J=base(N); J[idx,3*idx+1]=-1; J[idx,3*idx+2]=-1; rows.append(J)
    # corner
    dx=np.maximum(1-X,0); dy=np.maximum(1-Y,0)
    J=base(N)
    J[idx,3*idx]=-2*dx   # d/dX of dx^2 = 2*dx*(-1) when X<1
    J[idx,3*idx+1]=-2*dy
    J[idx,3*idx+2]=-2*R
    rows.append(J)
    m=len(IU[0]); i=IU[0]; j=IU[1]
    J=base(m)
    dX=X[i]-X[j]; dY=Y[i]-Y[j]; sR=R[i]+R[j]
    # wrt Xi, Yi, Ri
    J[np.arange(m),3*i]=2*dX; J[np.arange(m),3*i+1]=2*dY; J[np.arange(m),3*i+2]=-2*sR
    J[np.arange(m),3*j]=-2*dX; J[np.arange(m),3*j+1]=-2*dY; J[np.arange(m),3*j+2]=-2*sR
    rows.append(J)
    return np.vstack(rows)

def obj(z): return -np.sum(z[2::3])
def jobj(z):
    g=np.zeros(3*N); g[2::3]=-1.0; return g

def solve(z0, maxiter=500):
    bnds=[(0,W)]*(N)
    bnds=[]
    for i in range(N):
        bnds += [(0.0,W),(0.0,H),(1e-7,0.8)]
    res=minimize(obj,z0,method='SLSQP',jac=jobj,constraints=[{'type':'ineq','fun':cons,'jac':jac_cons}],
                 bounds=bnds,options={'maxiter':maxiter,'ftol':1e-14})
    c=cons(res.x)
    return res, c.min()

def pack_report(z):
    X=z[0::3];Y=z[1::3];R=z[2::3]
    return X,Y,R

def write_sol(z,path,shrink=1e-9):
    X=z[0::3];Y=z[1::3];R=z[2::3]
    R2=R-shrink
    lines=[]
    for i in range(N):
        lines.append("%.18f %.18f %.18f"%(X[i],Y[i],R2[i]))
    open(path,'w').write("\n".join(lines)+"\n")

if __name__=='__main__':
    # initial grid
    C=[[float(v) for v in l.split()] for l in open('/work/solution.txt')]
    pts=[(c[0],c[1]) for c in C]
    z0=np.zeros(3*N)
    for k,(x,y) in enumerate(pts):
        z0[3*k]=x; z0[3*k+1]=y; z0[3*k+2]=0.125
    t=time.time()
    res,mc=solve(z0)
    print("iter grid:",res.status,res.message,mc,-res.fun,time.time()-t)
    if mc>-1e-12:
        write_sol(res.x,'/work/best.txt')
