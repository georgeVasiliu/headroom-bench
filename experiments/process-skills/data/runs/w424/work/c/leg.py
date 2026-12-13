import sys
def legendre_seq(p, rot=0, a0=1):
    L=[0]*p
    qr=set((i*i)%p for i in range(1,p))
    for i in range(p):
        if i==0: L[i]=a0
        else: L[i]=1 if i in qr else -1
    # rotate
    return [L[(i+rot)%p] for i in range(p)]
def energy(a):
    n=len(a); E=0
    for k in range(1,n):
        s=sum(a[i]*a[i+k] for i in range(n-k))
        E+=s*s
    return E
for p in (179,181,173,167):
    best=None
    for a0 in (1,-1):
        for rot in range(p):
            a=legendre_seq(p,rot,a0)
            e=energy(a)
            if best is None or e<best[0]: best=(e,rot,a0,a)
    n=p
    print("p=%d best E=%d F=%.3f rot=%d a0=%d"%(p,best[0],n*n/(2*best[0]),best[1],best[2]))
    # windows of length 178 from best seq and from all rotations
    bb=None
    for a0 in (1,-1):
        for rot in range(p):
            a=legendre_seq(p,rot,a0)
            for s in range(p-178+1):
                w=a[s:s+178]
                e=energy(w)
                if bb is None or e<bb[0]: bb=(e,rot,a0,s)
    print("   len178 window best E=%d F=%.3f rot=%d a0=%d s=%d"%(bb[0],178*178/(2*bb[0]),bb[1],bb[2],bb[3]))
