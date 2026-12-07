import sys, random, time
sys.path.insert(0,'polypack'); from explore import *
sys.setrecursionlimit(100000)
def torus_tiling(c,a,b,node_limit=300000):
    O=orients(c)
    # placements covering a given cell
    cover={}
    for o in O:
        for (ax,ay) in o:           # anchor: cell (ax,ay) of piece on target cell
            for x in range(a):
                for y in range(b):
                    cells=tuple(sorted(((x+px-ax)%a,(y+py-ay)%b) for px,py in o))
                    if len(set(cells))==len(o): cover.setdefault((x,y),set()).add(cells)
    cover={k:list(v) for k,v in cover.items()}
    filled=set(); order=[(x,y) for y in range(b) for x in range(a)]; nodes=[0]; sol=[]
    def rec():
        nodes[0]+=1
        if nodes[0]>node_limit: return None
        tgt=None
        for q in order:
            if q not in filled: tgt=q; break
        if tgt is None: return True
        for cells in cover.get(tgt,[]):
            if any(q in filled for q in cells): continue
            filled.update(cells); sol.append(cells)
            r=rec()
            if r: return True
            filled.difference_update(cells); sol.pop()
            if r is None: return None
        return False
    r=rec()
    return r,sol
def greedy_density(c,n,tries,rnd):
    O=orients(c); best=0
    for _ in range(tries):
        occ=set(); cnt=0
        pl=[(o,x,y) for o in O for x in range(n) for y in range(n)]
        rnd.shuffle(pl)
        for o,x,y in pl:
            cells=[(x+px,y+py) for px,py in o]
            if all(0<=u<n and 0<=v<n and (u,v) not in occ for u,v in cells): occ.update(cells); cnt+=1
        best=max(best,cnt)
    return best
if __name__=='__main__':
    H=grow(7); rnd=random.Random(1)
    nt=[c for c in H if not any(translation_tiles(o) for o in orients(c))]
    for c in nt:
        res=[]
        for a,b in ((7,2),(7,4),(14,2),(7,6),(14,3),(14,4),(7,8),(14,5),(14,6),(21,4),(14,7)):
            r,sol=torus_tiling(c,a,b,60000)
            if r: res.append((a,b)); break
            if r is None: res.append(('?',a,b))
        print(c,'first torus tiling:',res[-3:] if res else 'none', flush=True)
