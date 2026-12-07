# exact-cover DFS on skew tori Z^2/<(a,0),(s,b)> for the chosen heptomino (all 8 orientations)
import sys, time
sys.path.insert(0,'polypack'); from explore import orients
sys.setrecursionlimit(100000)
PIECE=((0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1))
def red(x,y,a,s,b):
    k=y//b; y-=k*b; x=(x-k*s)%a; return (x,y)
def tiling(a,s,b,node_limit):
    O=orients(PIECE); cells=[(x,y) for y in range(b) for x in range(a)]
    cover={q:set() for q in cells}
    for o in O:
        for (x,y) in cells:
            cs=tuple(sorted(red(x+px,y+py,a,s,b) for px,py in o))
            if len(set(cs))==7:
                for q in cs: cover[q].add((cs,o,(x,y)))
    cover={k:list(v) for k,v in cover.items()}
    filled=set(); sol=[]; nodes=[0]
    def rec():
        nodes[0]+=1
        if nodes[0]>node_limit: return None
        tgt=None
        for q in cells:
            if q not in filled: tgt=q; break
        if tgt is None: return True
        for cs,o,xy in cover[tgt]:
            if any(q in filled for q in cs): continue
            filled.update(cs); sol.append((o,xy))
            r=rec()
            if r: return True
            filled.difference_update(cs); sol.pop()
            if r is None: return None
        return False
    return rec(),sol
if __name__=='__main__':
    t0=time.time(); found=[]
    for area in (14,28,42,56):
        for b in range(1,area+1):
            if area%b: continue
            a=area//b
            for s in range(a):
                r,sol=tiling(a,s,b,40000)
                if r: found.append((a,s,b)); print('TILING torus',a,s,b,sol,flush=True)
        if found: break
        print('area',area,'none found',round(time.time()-t0,1),flush=True)
