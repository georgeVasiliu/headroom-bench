import random, sys, itertools

N=23
def oned_triples(V):
    tr=[]
    for a in range(V+1):
        d=1
        while a+3*d<=V:
            tr.append((a,a+d,a+3*d)); d+=1
    return tr

def feasible_add(Z,v,trs_by_max):
    # check whether adding v creates a triple
    # roles
    for d in range(1,(v//3)+1):
        if (v-3*d) in Z and (v-2*d) in Z: return False
    for d in range(1,v+1):
        if (v-d) in Z and (v+2*d) in Z: return False
    d=1
    while v+3*d<=VMAX:
        if (v+d) in Z and (v+3*d) in Z: return False
        d+=1
    return True

def solve_1d(weights, iters=4000, seed=1):
    global VMAX
    VMAX=len(weights)-1
    best=None; bestw=-1
    rng=random.Random(seed)
    order0=sorted(range(len(weights)), key=lambda v:-weights[v])
    for it in range(iters):
        if it==0:
            order=order0
        else:
            order=sorted(range(len(weights)), key=lambda v:(-weights[v]+rng.random()*1.2))
        Z=set()
        for v in order:
            if feasible_add(Z,v,None): Z.add(v)
        w=sum(weights[v] for v in Z)
        # local add pass
        changed=True
        while changed:
            changed=False
            for v in order:
                if v not in Z and feasible_add(Z,v,None):
                    Z.add(v); w+=weights[v]; changed=True
        if w>bestw:
            bestw=w; best=set(Z)
    return best,bestw

def build(a,b,seed=1,iters=3000):
    vals={}
    for y in range(N):
        for x in range(N):
            vals.setdefault(a*x+b*y,[]).append((x,y))
    Vmax=max(vals)
    weights=[len(vals.get(v,[])) for v in range(Vmax+1)]
    Z,bw=solve_1d(weights,iters,seed)
    S=[]
    for v in Z: S.extend(vals[v])
    return S,bw

if __name__=='__main__':
    a,b=int(sys.argv[1]),int(sys.argv[2])
    seed=int(sys.argv[3]) if len(sys.argv)>3 else 1
    S,bw=build(a,b,seed)
    print('a,b',a,b,'weight sum',bw,'points',len(S))
    with open('cand.txt','w') as f:
        for (x,y) in sorted(S): f.write('%d %d\n'%(x,y))
