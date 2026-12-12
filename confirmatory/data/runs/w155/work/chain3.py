import glob, random, sys
from collections import defaultdict

def load_pool(files, minsize=28):
    seen=set(); out=[]
    for fn in files:
        L=open(fn).read().split('\n'); i=0
        while i<len(L):
            if not L[i].strip(): break
            n=int(L[i]); pts=tuple(tuple(map(int,L[i+1+k].split())) for k in range(n)); i+=1+n
            if n<minsize: continue
            k=frozenset(pts)
            if k in seen: continue
            seen.add(k); out.append(pts)
    return out

def main():
    P=load_pool(sorted(glob.glob('/work/pool*.txt')))
    rnd=random.Random(7)
    cand={}
    for p in P:
        n=len(p)
        for lo in range(0,n):
            for hi in range(lo+22,min(n,lo+34)+1):
                sub=p[lo:hi]
                key=(frozenset(sub),sub[0],sub[-1])
                cand.setdefault(key,sub)
    allC=list(cand.values())
    # stratified sample by size
    bysize=defaultdict(list)
    for c in allC: bysize[len(c)].append(c)
    C=[]
    for s in sorted(bysize):
        L=bysize[s]; rnd.shuffle(L); C.extend(L[:700])
    print("candidates",len(allC),"used",len(C),file=sys.stderr)
    sz=[len(c) for c in C]
    mask=[]
    for c in C:
        m=0
        for (x,y) in c: m|=1<<(x*8+y)
        mask.append(m)
    ep=[(c[0],c[-1]) for c in C]
    NC=len(C); NL=9
    bit=lambda p:1<<(p[0]*8+p[1])
    byend=defaultdict(list)
    for i,(a,b) in enumerate(ep):
        byend[a].append(i); byend[b].append(i)
    # DP backward
    best=[None]*NL
    best[NL-1]=sz[:]
    for z in range(NL-2,-1,-1):
        nxt=best[z+1]
        L={}
        for e in byend:
            lst=sorted(byend[e],key=lambda j:-nxt[j])[:40]
            L[e]=lst
        cur=[0]*NC
        for i in range(NC):
            a,b=ep[i]; mi=mask[i]; bv=0
            for e,lst in ((a,L[a]),(b,L[b])):
                be=bit(e)
                for j in lst:
                    if j==i: continue
                    if (mi & mask[j])!=be: continue
                    if nxt[j]>bv: bv=nxt[j]
                    break
            cur[i]=sz[i]+bv
        best[z]=cur
    print("DP top:",max(best[0]),file=sys.stderr)
    order=sorted(range(NC),key=lambda i:-best[0][i])[:800]
    besttot=0; bestchain=None
    for trial in range(20000):
        i0=rnd.choice(order)
        chain=[i0]; ok=True
        for z in range(1,NL):
            last=chain[-1]; a,b=ep[last]
            if z==1:
                opts=[a,b]
            else:
                prev=chain[-2]; inter=mask[prev]&mask[last]
                opts=[]
                for e in (a,b):
                    if inter==bit(e): opts=[b if e==a else a]
                if not opts: ok=False; break
            cands=[]
            for fe in opts:
                be=bit(fe); cnt=0
                for j in sorted(byend[fe],key=lambda j:-best[z][j]):
                    if j==last: continue
                    if (mask[j]&mask[last])!=be: continue
                    if z==NL-1 and (mask[j]&mask[i0])!=0: continue
                    cands.append((best[z][j],j)); cnt+=1
                    if cnt>=6: break
            if not cands: ok=False; break
            cands.sort(reverse=True)
            pick=cands[0] if rnd.random()<0.6 else rnd.choice(cands)
            chain.append(pick[1])
        if not ok: continue
        tot=sum(sz[i] for i in chain)
        if tot>besttot: besttot=tot; bestchain=chain[:]
    if bestchain is None:
        print("no chain",file=sys.stderr); return
    print("best total:",besttot,[sz[i] for i in bestchain],file=sys.stderr)
    out=[]
    for z,i in enumerate(bestchain):
        a,b=ep[i]
        if z==0:
            inter=mask[i]&mask[bestchain[1]]
            sh=a if inter==bit(a) else b
            start=b if sh==a else a
        else:
            inter=mask[bestchain[z-1]]&mask[i]
            start=a if inter==bit(a) else b
        seq=list(C[i]) if ep[i][0]==start else list(reversed(C[i]))
        assert seq[0]==start
        for (x,y) in seq: out.append((x,y,z))
    with open('/work/struct.txt','w') as f:
        for (x,y,z) in out: f.write("%d %d %d\n"%(x,y,z))
    print("wrote",len(out),file=sys.stderr)

main()
