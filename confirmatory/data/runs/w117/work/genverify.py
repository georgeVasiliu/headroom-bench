import sys
def main():
    dims=tuple(int(t) for t in sys.argv[1].split(','))
    if len(dims)==2: dims=(dims[0],dims[1],1)
    P=[tuple(int(x) for x in l.split()) for l in open(sys.argv[2]) if l.strip()]
    n=dims[0]*dims[1]*dims[2]
    pos={}
    for i,v in enumerate(P):
        if v in pos: return "INVALID repeat at %d"%i
        for k in range(3):
            if not (0<=v[k]<dims[k]): return "INVALID range"
        pos[v]=i
    def nb(v):
        out=set()
        for k in range(3):
            if dims[k]==1: continue
            for dd in (1,-1):
                w=list(v); w[k]=(w[k]+dd)%dims[k]; out.add(tuple(w))
        return out
    for i,v in enumerate(P):
        N=nb(v)
        if i+1<len(P) and P[i+1] not in N: return "INVALID notadj %d %d"%(i+1,i+2)
        for w in N:
            j=pos.get(w)
            if j is not None and abs(j-i)!=1: return "INVALID chord %d %d"%(i+1,j+1)
    return "OK %d / %d"%(len(P),n)
print(main())
