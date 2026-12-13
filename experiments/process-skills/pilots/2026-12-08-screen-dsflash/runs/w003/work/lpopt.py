import numpy as np, math, time, sys
from scipy.optimize import linprog
N=28; W=2.0; H=1.6

def corner_terms(x,y):
    dx=1.0-x; dy=1.0-y
    if dx<0: dx=0.0
    if dy<0: dy=0.0
    c=math.sqrt(dx*dx+dy*dy)
    if c>1e-12:
        gx=-dx/c; gy=-dy/c
    else:
        gx=gy=0.0
    return c,gx,gy

def build(x,y):
    # rows
    b=[]; rowa=[]; rowc=[]
    grads=[]
    k=0
    for i in range(N):
        vals=[(x[i],(1.0,0.0)),(y[i],(0.0,1.0)),(W-x[i],(-1.0,0.0)),(H-y[i],(0.0,-1.0))]
        c,gx,gy=corner_terms(x[i],y[i])
        vals.append((c,(gx,gy)))
        for (v,g) in vals:
            b.append(v); rowa.append([(k,i,1.0)]); grads.append({i:g}); k+=1
    pairs=[]
    for i in range(N):
        for j in range(i+1,N):
            d=math.hypot(x[i]-x[j],y[i]-y[j])
            b.append(d); rowa.append([(k,i,1.0),(k,j,1.0)])
            grads.append({i:((x[i]-x[j])/d if d>0 else 0.0,(y[i]-y[j])/d if d>0 else 0.0),
                          j:((x[j]-x[i])/d if d>0 else 0.0,(y[j]-y[i])/d if d>0 else 0.0)})
            pairs.append((i,j)); k+=1
    return np.array(b), rowa, grads, pairs

def lpval(x,y):
    b,rowa,grads,pairs=build(x,y)
    m=len(b)
    A=np.zeros((m,N))
    for r in rowa:
        for (kk,i,v) in r: A[kk,i]=v
    res=linprog(-np.ones(N),A_ub=A,b_ub=b,bounds=[(0,None)]*N,method='highs')
    if not res.success: return None,None,None,None
    return -res.fun, res.x, -res.ineqlin.marginals, grads

def ascent(x,y,iters=400,verbose=False):
    g,r,mu,grads=lpval(x,y)
    if g is None: return x,y,None,None
    step=0.02
    best=(g,x.copy(),y.copy(),r)
    for it in range(iters):
        gx=np.zeros(N); gy=np.zeros(N)
        for k,gr in enumerate(grads):
            m=mu[k]
            if m<=1e-12: continue
            for i,(ddx,ddy) in gr.items():
                gx[i]+=m*ddx; gy[i]+=m*ddy
        # normalize
        nrm=max(np.abs(gx).max(),np.abs(gy).max())
        if nrm<1e-9: break
        while True:
            xn=x+step*gx; yn=y+step*gy
            xn=np.clip(xn,0,W); yn=np.clip(yn,0,H)
            # push out of removed corner
            bad=(xn>1.0)&(yn>1.0)
            if bad.any():
                xn[bad]=np.minimum(xn[bad],1.0)
            g2,r2,mu2,grads2=lpval(xn,yn)
            if g2 is not None and g2>g+1e-12:
                x,y,g,r,mu,grads=xn,yn,g2,r2,mu2,grads2
                if g>best[0]: best=(g,x.copy(),y.copy(),r.copy())
                step*=1.3
                break
            else:
                step*=0.4
                if step<1e-9: return best[1],best[2],best[0],best[3]
    return best[1],best[2],best[0],best[3]

if __name__=='__main__':
    rng=np.random.default_rng(0)
    x=rng.uniform(0,W,5); y=rng.uniform(0,H,5)
    # tiny sign check
    x=np.array([0.5]*N)+rng.normal(0,0.02,N); y=np.array([0.5]*N)+rng.normal(0,0.02,N)
    bad=(x>1)&(y>1); x[bad]=1.0
    g,r,mu,grads=lpval(x,y)
    print('g',g)
    eps=1e-5
    # predicted derivative in direction +x[0]
    dg=0.0
    for k,gr in enumerate(grads):
        dg+=mu[k]*gr.get(0,(0,0))[0]
    x2=x.copy(); x2[0]+=eps
    g2,_,_,_=lpval(x2,y)
    print('pred',dg,'fd',(g2-g)/eps)
