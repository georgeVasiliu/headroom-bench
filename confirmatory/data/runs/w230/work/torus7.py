import sys, random
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
cur=list(P); shapes=set()
for _ in range(4):
    cur=[(y,-x) for x,y in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for x,y in cur]))
SHAPES=sorted(shapes)
print("shapes",len(SHAPES))

def solve_torus(W,H,budget=0,seed=0,limit=2000000):
    """exact cover on WxH torus, returns list of unwrapped cell lists"""
    cells=[(x,y) for y in range(H) for x in range(W)]
    idx={c:i for i,c in enumerate(cells)}
    pls=[]
    for s in SHAPES:
        w=max(a for a,b in s); h=max(b for a,b in s)
        for ty in range(H):
            for tx in range(W):
                cs=[((tx+a)%W,(ty+b)%H) for a,b in s]
                if len(set(cs))<7: continue
                mask=0
                for c in cs: mask|=1<<idx[c]
                unw=[(tx+a,ty+b) for a,b in s]
                pls.append((mask,unw))
    # dedupe
    seen=set(); P2=[]
    for m,u in pls:
        if m in seen: continue
        seen.add(m); P2.append((m,u))
    pls=P2
    print("placements",len(pls))
    bycell=[[] for _ in range(W*H)]
    for pi,(m,u) in enumerate(pls):
        mm=m
        while mm:
            b=mm&-mm; i=b.bit_length()-1; bycell[i].append(pi); mm^=b
    allmask=(1<<(W*H))-1
    rnd=random.Random(seed)
    sol=[]
    nodes=[0]
    def rec(covered):
        nodes[0]+=1
        if nodes[0]>limit: raise TimeoutError
        if covered==allmask: return True
        best=None;bestn=10**9
        un=allmask&~covered
        mm=un
        while mm:
            b=mm&-mm; i=b.bit_length()-1; mm^=b
            cnt=0
            for pi in bycell[i]:
                if pls[pi][0]&covered==0: cnt+=1
            if cnt<bestn:
                bestn=cnt; best=i
                if cnt==0: break
        if bestn==0: return False
        cands=[pi for pi in bycell[best] if pls[pi][0]&covered==0]
        rnd.shuffle(cands)
        for pi in cands:
            sol.append(pls[pi][1])
            if rec(covered|pls[pi][0]): return True
            sol.pop()
        return False
    if rec(0): return sol, nodes[0]
    return None, nodes[0]

if __name__=="__main__":
    W=int(sys.argv[1]);H=int(sys.argv[2])
    s,n=solve_torus(W,H)
    print("found",s is not None,"nodes",n)
    if s:
        for u in s: print(u)
