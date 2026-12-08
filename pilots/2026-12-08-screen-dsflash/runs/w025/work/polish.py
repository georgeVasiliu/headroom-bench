import numpy as np, scipy.optimize as so, time, sys
sys.path.insert(0,'/work')
import opt
N=28; W=2.0; H=1.6
IU,JU=np.triu_indices(N,1)
def cons(z):
    xs=z[0::3];ys=z[1::3];rs=z[2::3]
    dxc=np.maximum(1-xs,0);dyc=np.maximum(1-ys,0)
    dxx=xs[IU]-xs[JU];dyy=ys[IU]-ys[JU]
    return np.concatenate([xs-rs,ys-rs,W-xs-rs,H-ys-rs,dxc*dxc+dyc*dyc-rs*rs,
                           dxx*dxx+dyy*dyy-(rs[IU]+rs[JU])**2])
def jac(z):
    xs=z[0::3];ys=z[1::3];rs=z[2::3]
    n=5*N+len(IU); J=np.zeros((n,3*N)); a=np.arange(N)
    J[a,3*a]=1; J[a,3*a+2]=-1
    J[N+a,3*a+1]=1; J[N+a,3*a+2]=-1
    J[2*N+a,3*a]=-1; J[2*N+a,3*a+2]=-1
    J[3*N+a,3*a+1]=-1; J[3*N+a,3*a+2]=-1
    dxc=np.maximum(1-xs,0);dyc=np.maximum(1-ys,0)
    J[4*N+a,3*a]=-2*dxc; J[4*N+a,3*a+1]=-2*dyc; J[4*N+a,3*a+2]=-2*rs
    dxx=xs[IU]-xs[JU];dyy=ys[IU]-ys[JU];rr=rs[IU]+rs[JU]
    ar=np.arange(len(IU)); r0=5*N
    J[r0+ar,3*IU]=2*dxx; J[r0+ar,3*JU]=-2*dxx
    J[r0+ar,3*IU+1]=2*dyy; J[r0+ar,3*JU+1]=-2*dyy
    J[r0+ar,3*IU+2]=-2*rr; J[r0+ar,3*JU+2]=-2*rr
    return J
fun=lambda z:-z[2::3].sum()
jacf=lambda z: np.tile([0.,0.,-1.],N)
lb=np.tile([0.,0.,0.],N); ub=np.tile([W,H,1.],N)
def slsqp(z,maxiter=1000,ftol=1e-14):
    res=so.minimize(fun,z,jac=jacf,method='SLSQP',
        constraints=[{'type':'ineq','fun':cons,'jac':jac}],
        bounds=list(zip(lb,ub)), options={'maxiter':maxiter,'ftol':ftol})
    return res
def trust(z,maxiter=500):
    from scipy.optimize import NonlinearConstraint, Bounds
    res=so.minimize(fun,z,jac=jacf,method='trust-constr',
        constraints=[NonlinearConstraint(cons,0,np.inf,jac=jac)],
        bounds=Bounds(lb,ub), options={'maxiter':maxiter,'gtol':1e-12,'xtol':1e-16,'barrier_tol':1e-12})
    return res
if __name__=='__main__':
    z=np.loadtxt(sys.argv[1]).ravel()
    t=time.time()
    for it in range(4):
        z=z.copy(); z[2::3]*=0.995
        r=slsqp(z)
        print('slsqp',it,'score',r.fun*-1,'mincon',cons(r.x).min(),'t',round(time.time()-t,2),flush=True)
        z=r.x
    np.savetxt('pol_slsqp.txt',z.reshape(N,3),fmt='%.17g')
    print('repaired',opt.repair(z)[2::3].sum())
